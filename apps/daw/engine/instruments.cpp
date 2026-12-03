#include "instruments.hpp"
#include "tables.hpp"

#include "audphys/audphys.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace daw {

using namespace audphys;

namespace {

const double PI = std::numbers::pi;
double note_hz(int n) { return 440.0 * std::pow(2.0, (n - 69) / 12.0); }
double lerp(double a, double b, double t) { return a + (b - a) * t; }
double clamp01(double t) { return std::clamp(t, 0.0, 1.0); }
std::size_t samples(double seconds) { return std::size_t(std::max(0.0, seconds) * RATE); }

// Gentle stereo placement by pitch (low left, high right), as seen from the player
void pan(const std::vector<float>& mono, int note, double spread, Stereo& out) {
	const double p = std::clamp((note - 60) / 36.0, -1.0, 1.0) * spread;
	const double gl = std::cos(0.25 * PI * (1 + p)), gr = std::sin(0.25 * PI * (1 + p));
	out.left.resize(mono.size());
	out.right.resize(mono.size());
	for (std::size_t k = 0; k < mono.size(); ++k) { out.left[k] = float(gl * mono[k]); out.right[k] = float(gr * mono[k]); }
}

// A damper or a muting finger: after `hold`, the sound dies with time constant tau
void damp(Stereo& s, double hold, double tau) {
	const std::size_t k0 = samples(hold);
	for (std::size_t k = k0; k < s.left.size(); ++k) {
		const float g = float(std::exp(-double(k - k0) / (tau * RATE)));
		s.left[k] *= g;
		s.right[k] *= g;
	}
}

// Fourth-order Butterworth high-pass (two sections): removes sub-audio motion (a bar bouncing on its cords)
void highpass(std::vector<float>& y, double fc) {
	const double wc = std::tan(PI * fc / RATE), k = 1.0 / (1.0 + std::sqrt(2.0) * wc + wc * wc);
	for (int section = 0; section < 2; ++section) {
		double x1 = 0, x2 = 0, y1 = 0, y2 = 0;
		for (float& s : y) {
			const double x0 = s, y0 = k * (x0 - 2 * x1 + x2) - k * 2 * (wc * wc - 1) * y1 - k * (1 - std::sqrt(2.0) * wc + wc * wc) * y2;
			x2 = x1; x1 = x0; y2 = y1; y1 = y0;
			s = float(y0);
		}
	}
}

void scale(Stereo& s, double g) {
	for (auto& v : s.left) v = float(v * g);
	for (auto& v : s.right) v = float(v * g);
}

std::vector<Mode> mode_list(const ModalModel& m, const Point& excite, const Point& listen, int part, double max_hz = 20000.0) {
	std::vector<Mode> out;
	double top = 0.0;
	std::vector<double> amp;
	for (std::size_t n = 0; n < m.count(); ++n) {
		const double a = std::abs(m.shape(n, excite) * m.shape(n, listen)) / (m.modal_mass(n) * std::max(m.omega(n), 1.0));
		amp.push_back(a);
		top = std::max(top, a);
	}
	for (std::size_t n = 0; n < m.count(); ++n) {
		const double hz = m.omega(n) / (2 * PI);
		if (hz > max_hz) break;
		out.push_back({ hz, m.decay_rate(n) > 0 ? std::log(1000.0) / m.decay_rate(n) : 99.0,
		                20.0 * std::log10(std::max(amp[n] / std::max(top, 1e-300), 1e-6)), part });
	}
	return out;
}

Stereo from_channels(const std::vector<std::vector<float>>& y) {
	Stereo s;
	s.left = y.at(0);
	s.right = y.size() > 1 ? y[1] : y[0];
	return s;
}

// ======================================================================================================
// Piano: three hinged stiff steel strings per note (two in the bass), struck by a felt hammer
// (Chaigne & Askenfelt's nonlinear felt law). Sound: the force the strings put on the bridge.
// ======================================================================================================
struct PianoString { double L, T, mu, r_core, r_out; bool wound; };

PianoString piano_string(int n) {
	const double f = note_hz(n);
	PianoString s;
	s.wound = n < 46;
	s.L = std::min(1.45, 0.62 * std::pow(2.0, (60 - n) / 13.3));                    // speaking length
	s.T = n >= 48 ? 700.0 + 2.0 * (n - 60) : 676.0 + 45.0 * (48 - n);               // tension [N]
	s.mu = s.T / std::pow(2.0 * s.L * f, 2.0);
	s.r_core = s.wound ? 0.45e-3 + 0.015e-3 * (46 - n) : std::sqrt(s.mu / (7850.0 * PI));
	// stiffness raises the fundamental by sqrt(1 + B), B = pi^3 E r^4 / (4 T L^2): a piano tuner would
	// compensate, so the flexible-string frequency is set that much lower (two passes: r depends on mu)
	for (int pass = 0; pass < 2; ++pass) {
		const double B = PI * PI * PI * 2.0e11 * std::pow(s.r_core, 4) / (4.0 * s.T * s.L * s.L);
		s.mu = s.T / std::pow(2.0 * s.L * f / std::sqrt(1.0 + B), 2.0);
		if (!s.wound) s.r_core = std::sqrt(s.mu / (7850.0 * PI));
	}
	s.r_out = s.wound ? std::sqrt(s.mu / (8500.0 * PI)) : s.r_core;
	return s;
}

struct Felt { double mass, K, p; };
Felt piano_hammer(int n) {
	// Chaigne & Askenfelt's C2, C4, C7 hammers, interpolated in log by note
	const double t = n < 60 ? clamp01((n - 36) / 24.0) : clamp01((n - 60) / 36.0);
	if (n < 60) return { std::exp(lerp(std::log(4.9e-3), std::log(2.97e-3), t)), std::exp(lerp(std::log(4e8), std::log(4.5e9), t)), lerp(2.3, 2.5, t) };
	return { std::exp(lerp(std::log(2.97e-3), std::log(2.2e-3), t)), std::exp(lerp(std::log(4.5e9), std::log(2.6e10), t)), lerp(2.5, 3.0, t) };
}

ModalModel piano_model(int n, double detune_cents) {
	PianoString s = piano_string(n);
	const double T = s.T * std::pow(2.0, 2.0 * detune_cents / 1200.0);
	const strings::String str(s.L, s.mu, T, s.r_out, { 2.0e11, 1.0 });
	ModalModel m = strings::stiff_modal_model(str, s.r_core, Air(), 2 * PI * std::min(9000.0, 40.0 * note_hz(n) + 2000.0));
	const double b1 = 0.5 * std::pow(note_hz(n) / 262.0, 0.3), b3 = 6.25e-9;
	for (std::size_t k = 0; k < m.count(); ++k) m.set_decay_rate(k, b1 + b3 * m.omega(k) * m.omega(k));
	return m;
}

Stereo piano(int n, double vel, double hold, const double* P) {
	const double hardness = P[0], beta = P[1], detune = P[2];
	const PianoString s = piano_string(n);
	const Felt felt = piano_hammer(n);
	const double speed = 0.4 + 4.6 * vel * vel;
	const int unison = s.wound ? 2 : 3;
	Instrument ins(RATE);
	for (int u = 0; u < unison; ++u) {
		const double cents = unison == 3 ? (u - 1) * detune : (u == 0 ? -0.5 : 0.5) * detune;
		const auto p = ins.add_part(piano_model(n, cents));
		ins.add<Hammer>(ins.at(p, { beta * s.L }), felt.mass, felt.K * hardness, felt.p, speed);
		const double dx = 0.004 * s.L;
		ins.add_pickup(ins.at(p, { s.L - dx }), Measure::Displacement, s.T / dx);
	}
	const double tail = n < 89 ? 0.6 : 3.0;  // the top notes have no dampers
	auto y = ins.render(samples(hold + tail));
	Stereo out;
	pan(y[0], n, 0.6, out);
	if (n < 89) damp(out, hold, 0.12);
	scale(out, 0.004 * std::pow(2.0, std::max(0, n - 60) / 18.0));  // voicing: a technician evens out the treble
	return out;
}

std::vector<Mode> piano_modes(int n, const double* P) {
	const PianoString s = piano_string(n);
	return mode_list(piano_model(n, 0.0), { P[1] * s.L }, { s.L * 0.996 }, 0, 12000.0);
}

// ======================================================================================================
// Classical guitar: nylon strings (approximate D'Addario EJ45 tensions) on a 650 mm scale, each free at
// the bridge end and joined there to the braced spruce top (finite elements, tables.cpp). Sound: two
// microphones 0.5 m in front of the top, hearing every top mode, plus (blend) the string's own motion.
// ======================================================================================================
struct GuitarStringSpec { int open; double tension, radius; bool wound; };
const GuitarStringSpec GUITAR[6] = {
	{ 40, 69.9, 0.55e-3, true }, { 45, 69.7, 0.45e-3, true }, { 50, 69.1, 0.37e-3, true },
	{ 55, 57.8, 0.51e-3, false }, { 59, 57.4, 0.41e-3, false }, { 64, 72.2, 0.36e-3, false } };
const double GUITAR_SCALE = 0.65;
const double GUITAR_TUNE[6] = { 8.75, 51.87, -2.37, 1.57, 14.73, 2.60 };  // cents, measured with render_check

int guitar_string_for(int n) {
	for (int s = 5; s >= 0; --s)
		if (n >= GUITAR[s].open && (n - GUITAR[s].open <= 4 || (s == 5 && n - GUITAR[s].open <= 19))) return s;
	return 0;
}

ModalModel guitar_string(int n, int s, double damping) {
	const auto& g = GUITAR[s];
	const double fret = std::max(0, n - g.open);
	const double L = GUITAR_SCALE * std::pow(2.0, -fret / 12.0), f0 = note_hz(g.open);
	const double mu = g.tension / std::pow(2.0 * GUITAR_SCALE * f0, 2.0);
	const double eta = (g.wound ? 8e-4 : 4e-4) * damping;
	// tuned by ear: the top pulls each open string slightly flat (most the low E, close to the top's
	// lowest mode); the tension is raised by the measured amount, as a player tunes
	const double T = g.tension * std::pow(2.0, 2.0 * GUITAR_TUNE[s] / 1200.0);
	const strings::String str(L, mu, T, g.radius, { 5e9, 5e9 * eta });
	return strings::modal_model(str, Air(), 2 * PI * 8000.0, strings::End::Free, strings::End::Fixed);  // x = 0 at the bridge
}

ModalModel guitar_top() {
	using namespace tables;
	std::vector<double> w, a, m;
	// the tables carry a loss factor of 0.015; a finished, varnished top measures Q ~ 15-40, so 0.035 is used
	for (int k = 0; k < guitar_body_count; ++k) { w.push_back(guitar_body[k].omega); a.push_back(guitar_body[k].decay * 0.035 / 0.015); m.push_back(guitar_body[k].mass); }
	ModalModel model(w, a, m, [](std::size_t n, const Point& p) {
		const int k = int(std::lround(p.x));
		return (k >= 0 && k < GUITAR_SADDLES) ? guitar_body[n].phi[k] : 0.0;
	});
	model.set_static_compliance([](const Point& p, const Point& q) {
		const int i = int(std::lround(p.x)), j = int(std::lround(q.x));
		return guitar_compliance[i * GUITAR_SADDLES + j];
	});
	return model;
}

// The top's sound field, stored per mode for the two microphone positions
class StoredField : public acoustics::Radiator {
public:
	void field(std::size_t n, double, const Point& x, acoustics::Complex& p, std::array<acoustics::Complex, 3>& g) const override {
		const int mic = x.x < 0 ? 0 : 1;
		const double* f = tables::guitar_body[n].field[mic];
		p = { f[0], f[1] };
		g = { acoustics::Complex(f[2], f[3]), acoustics::Complex(f[4], f[5]), acoustics::Complex(f[6], f[7]) };
	}
	Point reference() const override { return { tables::guitar_centre[0], tables::guitar_centre[1], tables::guitar_centre[2] }; }
	std::size_t modes() const override { return std::size_t(tables::guitar_body_count); }
};

Stereo guitar(int n, double vel, double hold, const double* P) {
	const double where = P[0], blend = P[1], damping = P[2];
	const int s = guitar_string_for(n);
	const double L = GUITAR_SCALE * std::pow(2.0, -double(std::max(0, n - GUITAR[s].open)) / 12.0);
	Instrument ins(RATE);
	const auto str = ins.add_part(guitar_string(n, s, damping));
	const auto body = ins.add_part(guitar_top());
	ins.connect(ins.at(str, { 0.0 }), ins.at(body, { double(s), 0, 0 }));
	ins.set_radiator(body, std::make_shared<StoredField>());
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { tables::guitar_mic[c][0], tables::guitar_mic[c][1], tables::guitar_mic[c][2] };
		mic.self_noise_dba = -60.0;
		mic.seed = unsigned(7 + c);
		ins.add_microphone(mic, std::size_t(c));
		ins.add_pickup(ins.at(str, { 0.03 * L }), Measure::Velocity, 0.02 * blend, std::size_t(c));
	}
	ins.pluck(ins.at(str, { where * L }), (0.4 + 2.6 * vel) * 1e-3);
	auto y = ins.render(samples(hold + 2.5));
	Stereo out = from_channels(y);
	damp(out, hold, 0.08);
	scale(out, 0.9);
	return out;
}

std::vector<Mode> guitar_modes(int n, const double* P) {
	const int s = guitar_string_for(n);
	const double L = GUITAR_SCALE * std::pow(2.0, -double(std::max(0, n - GUITAR[s].open)) / 12.0);
	auto a = mode_list(guitar_string(n, s, P[2]), { P[0] * L }, { 0.03 * L }, 0, 8000.0);
	auto b = mode_list(guitar_top(), { double(s), 0, 0 }, { double(s), 0, 0 }, 1, 8000.0);
	a.insert(a.end(), b.begin(), b.end());
	return a;
}

// ======================================================================================================
// Marimba: rosewood bars whose length and arch depth were found by root searches over a finite-element
// Timoshenko beam (generate_tables.cpp) so that f1 is the note and f2 = 4 f1. Hung on cords at the
// fundamental's nodes (2 kN/m springs), struck by a mallet; the end of the bar is heard.
// ======================================================================================================
const tables::MarimbaBar& marimba_bar(int n) {
	for (int k = 0; k < tables::marimba_count; ++k) if (tables::marimba[k].note == n) return tables::marimba[k];
	throw std::invalid_argument("marimba: note out of range");
}

std::map<int, ModalModel>& marimba_cache() { static std::map<int, ModalModel> c; return c; }

ModalModel marimba_model(int n, double eta) {
	auto& cache = marimba_cache();
	auto it = cache.find(n);
	if (it == cache.end()) {
		const auto& b = marimba_bar(n);
		fem::Beam beam;
		beam.length = b.length; beam.E = 2.0e10; beam.G = 1.5e9; beam.density = 1050.0;
		const double L = b.length, d = b.depth, w = b.width, t = b.thickness;
		beam.section = [=](double x) {
			const double u = (x - 0.5 * L) / (0.25 * L);
			return fem::Section::rectangle(w, std::abs(u) < 1.0 ? t - d * (1.0 - u * u) : t);
		};
		const double node = 0.224 * L;
		beam.supports = { { { node, 0, 0 }, 2000.0 }, { { L - node, 0, 0 }, 2000.0 } };
		it = cache.emplace(n, fem::modal_model(beam, 2 * PI * 12000.0, 0.0)).first;
	}
	ModalModel m = it->second;
	m.set_loss_factor(eta);
	return m;
}

Stereo marimba(int n, double vel, double, const double* P) {
	const double hard = P[0], where = P[1], eta = P[2];
	const double L = marimba_bar(n).length;
	Instrument ins(RATE);
	const auto p = ins.add_part(marimba_model(n, eta));
	ins.add<Mallet>(ins.at(p, { where * L }), 0.0, 0.004 + 0.03 * vel, lerp(2.5e-3, 0.35e-3, hard));
	ins.add_pickup(ins.at(p, { 0.02 * L }), Measure::Velocity);
	auto y = ins.render(samples(n < 60 ? 2.5 : 1.8));  // struck: the key's hold time does not matter
	highpass(y[0], 60.0);
	Stereo out;
	pan(y[0], n, 0.8, out);
	scale(out, 1.2);
	return out;
}

std::vector<Mode> marimba_modes(int n, const double* P) {
	const double L = marimba_bar(n).length;
	auto m = mode_list(marimba_model(n, P[2]), { P[1] * L }, { 0.02 * L }, 0, 20000.0);
	m.erase(std::remove_if(m.begin(), m.end(), [](const Mode& x) { return x.hz < 40.0; }), m.end());  // bouncing on the cords
	return m;
}

// ======================================================================================================
// Glockenspiel: steel bars 32 x 8 mm, free-free (exact Timoshenko modes), length found per note by a
// root search; struck near the middle with a hard mallet.
// ======================================================================================================
bars::Bar glock_bar(double L) {
	const double b = 0.032, h = 0.008;
	return bars::Bar::isotropic(L, b * h, b * h * h * h / 12.0, 2.0e11, 0.3, 7850.0, 5.0 / 6.0);
}

double glock_length(int n) {
	static std::map<int, double> cache;
	auto it = cache.find(n);
	if (it != cache.end()) return it->second;
	const double f = note_hz(n);
	const double L = brent([f](double L) {
		bars::BarModes m(glock_bar(L), bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 2 * PI * 4.0 * f);
		return (m.count() ? m.omega(0) / (2 * PI) : 1e6) - f;
	}, 0.02, 0.4, 1e-10, std::size_t(200));
	cache[n] = L;
	return L;
}

ModalModel glock_model(int n, double eta) {
	return bars::modal_model(glock_bar(glock_length(n)), bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 2 * PI * 20000.0, eta);
}

Stereo glockenspiel(int n, double vel, double, const double* P) {
	const double hard = P[0], where = P[1], eta = P[2];
	const double L = glock_length(n);
	Instrument ins(RATE);
	const auto p = ins.add_part(glock_model(n, eta));
	ins.add<Mallet>(ins.at(p, { where * L }), 0.0, 0.002 + 0.012 * vel, lerp(0.9e-3, 0.12e-3, hard));
	ins.add_pickup(ins.at(p, { 0.03 * L }), Measure::Velocity);
	auto y = ins.render(samples(4.0));
	Stereo out;
	pan(y[0], n, 0.7, out);
	scale(out, 8.0 * std::pow(2.0, (n - 79) / 24.0));  // evened out: small top bars are quieter
	return out;
}

std::vector<Mode> glock_modes(int n, const double* P) {
	const double L = glock_length(n);
	return mode_list(glock_model(n, P[2]), { P[1] * L }, { 0.03 * L }, 0, 20000.0);
}

// ======================================================================================================
// Timpani: air-loaded heads (air on both faces, closed kettle of volume 1.2 pi a^3); tension per note
// solved so the (1,1) mode, the pitch, is the note. 80 cm drum for D2-B2, 64 cm for C3-A3. Heard by
// two microphones 1.2 m above the head.
// ======================================================================================================
const tables::TimpaniNote& timpani_note(int n) {
	for (int k = 0; k < tables::timpani_count; ++k) if (tables::timpani[k].note == n) return tables::timpani[k];
	throw std::invalid_argument("timpani: note out of range");
}

// The mallet strikes on the x axis and both microphones lie in the plane y = 0, so the sin partner of
// every mode is neither excited nor heard: only the cos partners are kept (half the work)
ModalModel timpani_model(int n, double eta) {
	const auto& tn = timpani_note(n);
	std::vector<double> w, a, m;
	std::vector<std::pair<int, double>> shape;
	for (int k = tn.first; k < tn.first + tn.count; ++k) {
		const auto& t = tables::timpani_modes[k];
		// tables used a head loss factor of 1e-3: swap it for eta, keep the radiation damping
		w.push_back(t.omega);
		a.push_back(t.decay + 0.5 * (eta - 1e-3) * t.omega);
		m.push_back(t.mass);
		shape.push_back({ t.m, t.j });
	}
	const double R = tn.radius;
	return ModalModel(w, a, m, [shape, R](std::size_t i, const Point& p) {
		const double r = std::hypot(p.x, p.y);
		if (r > R) return 0.0;
		return special::bessel(double(shape[i].first), shape[i].second * r / R) * std::cos(shape[i].first * std::atan2(p.y, p.x));
	});
}

// The head's sound at the two microphones, computed once per mode by generate_tables.cpp (the Rayleigh
// integral over the head is the slow part).
class TimpaniField : public acoustics::Radiator {
public:
	explicit TimpaniField(int n) {
		const auto& tn = timpani_note(n);
		for (int k = tn.first; k < tn.first + tn.count; ++k) table.push_back(k);
	}
	void field(std::size_t n, double, const Point& x, acoustics::Complex& p, std::array<acoustics::Complex, 3>& g) const override {
		const int k = table[n];
		p = k < 0 ? acoustics::Complex() : acoustics::Complex(tables::timpani_modes[k].mic[x.x < 0 ? 0 : 1][0], tables::timpani_modes[k].mic[x.x < 0 ? 0 : 1][1]);
		g = {};
	}
	Point reference() const override { return {}; }
	std::size_t modes() const override { return table.size(); }
private:
	std::vector<int> table;
};

Stereo timpani(int n, double vel, double, const double* P) {
	const double hard = P[0], where = P[1], eta = P[2];
	const auto& tn = timpani_note(n);
	const ModalModel model = timpani_model(n, eta);
	Instrument ins(RATE);
	const auto p = ins.add_part(model);
	ins.set_radiator(p, std::make_shared<TimpaniField>(n));
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { c ? 0.4 : -0.4, 0.0, 1.2 };
		mic.self_noise_dba = -60.0;
		ins.add_microphone(mic, std::size_t(c));
	}
	ins.add<Mallet>(ins.at(p, { where * tn.radius, 0.0, 0.0 }), 0.0, 0.03 + 0.25 * vel * vel, lerp(6e-3, 1.4e-3, hard));
	auto y = ins.render(samples(4.0));
	Stereo out = from_channels(y);
	scale(out, 0.6);
	return out;
}

std::vector<Mode> timpani_modes(int n, const double* P) {
	const auto& tn = timpani_note(n);
	return mode_list(timpani_model(n, P[2]), { P[1] * tn.radius, 0.0, 0.0 }, { 0.3 * tn.radius, 0.2 * tn.radius, 0.0 }, 0, 20000.0);
}

// ======================================================================================================
// Clarinet: a cylindrical bore (7.5 mm radius) whose length is solved per note, a single reed, and a
// microphone 1 m from the open end. The player's breath rises in 25 ms and falls in 30 ms.
// ======================================================================================================
// Bore length whose first impedance peak is at frequency f
double bore_length(double f) {
	const double target = 2 * PI * f;
	return brent([target](double L) {
		const auto m = pipes::input_modal_model(pipes::Pipe(L, 0.0075), 1.5 * target + 2 * PI * 400.0);
		return (m.count() ? m.omega(0) : 1e9) - target;
	}, 0.03, 1.5, 1e-9, std::size_t(200));
}

std::vector<float> clarinet_play(double length, int n, double vel, double hold, const double* P, bool mic_only);

// Frequency actually played: zero crossings of the mouthpiece pressure between 0.2 and 0.5 s
double played_frequency(double length, int n, const double* P) {
	const auto y = clarinet_play(length, n, 0.8, 0.6, P, false);
	const std::size_t a = samples(0.2), b = samples(0.5);
	double mean = 0.0;
	for (std::size_t k = a; k < b; ++k) mean += y[k] / double(b - a);
	double first = -1, last = -1;
	int count = 0;
	for (std::size_t k = a + 1; k < b; ++k)
		if (y[k - 1] < mean && y[k] >= mean) {
			const double t = double(k - 1) + (mean - y[k - 1]) / (y[k] - y[k - 1]);
			if (first < 0) first = t; else ++count;
			last = t;
		}
	return count > 0 ? count * RATE / (last - first) : 0.0;
}

// The reed plays a little above the bore's resonance (more for low notes and strong breath). Like a
// player, the instrument is tuned: two secant steps on the bore length, per note and reed setting.
double clarinet_length(int n, const double* P) {
	static std::map<std::tuple<int, long, long>, double> cache;
	const auto key = std::make_tuple(n, std::lround(P[0] * 100), std::lround(P[1] * 20));
	auto it = cache.find(key);
	if (it != cache.end()) return it->second;
	const double f = note_hz(n);
	double L0 = bore_length(f), f0 = played_frequency(L0, n, P);
	double L = L0;
	if (f0 > 0.0) {
		double L1 = L0 * f0 / f, f1 = played_frequency(L1, n, P);
		L = L1;
		if (f1 > 0.0 && std::abs(f1 - f0) > 1e-9) L = L1 + (f - f1) * (L1 - L0) / (f1 - f0);
	}
	cache[key] = L;
	return L;
}

std::vector<float> clarinet_play(double length, int n, double vel, double hold, const double* P, bool mic) {
	(void)n;
	const double zeta = P[0], breath = P[1], blend = P[2];
	const pipes::Pipe bore(length, 0.0075);
	const ModalModel model = pipes::input_modal_model(bore, 2 * PI * 7000.0);
	const double PM = 6000.0, Z0 = bore.characteristic_impedance();
	const double A = zeta / (Z0 * std::sqrt(2.0 / (1.2 * PM)));
	const double r = Z0 / (zeta * std::abs(bore.input_impedance(model.omega(0))));
	const double x = brent([r](double x) { return (3.0 * x - 1.0) / (2.0 * std::sqrt(x)) - r; }, 0.3, 1.0, 1e-12, std::size_t(100));
	const double pm = std::min(0.95, x * (1.06 + (0.12 + 0.5 * vel) * breath)) * PM;
	Instrument ins(RATE);
	const auto p = ins.add_part(model);
	const Site mouth = ins.at(p, {});
	auto& reed = ins.add<Reed>(mouth, 0.0, PM, A);
	if (mic) {
		ins.set_radiator(p, pipes::end_radiator(bore, model, Point{ 0, 0, 0 }));
		acoustics::Microphone m;
		m.position = { 0.3, 0.0, 0.95 };
		m.self_noise_dba = -60.0;
		ins.add_microphone(m, 0);
		ins.add_pickup(mouth, Measure::Velocity, 2e-6 * blend, 0);
	} else {
		ins.add_pickup(mouth, Measure::Velocity, 1.0, 0);
	}
	std::vector<float> mono(samples(hold + 0.35));
	for (std::size_t k = 0; k < mono.size(); ++k) {
		const double t = double(k) / RATE;
		double env = std::min(1.0, t / 0.025);
		if (t > hold) env *= std::max(0.0, 1.0 - (t - hold) / 0.03);
		reed.set_pressure(pm * env);
		ins.step();
		mono[k] = float(ins.output(0));
	}
	return mono;
}

Stereo clarinet(int n, double vel, double hold, const double* P) {
	const auto mono = clarinet_play(clarinet_length(n, P), n, vel, hold, P, true);
	Stereo out;
	pan(mono, n, 0.3, out);
	scale(out, 8.0);
	return out;
}

std::vector<Mode> clarinet_modes(int n, const double* P) {
	const ModalModel m = pipes::input_modal_model(pipes::Pipe(clarinet_length(n, P), 0.0075), 2 * PI * 7000.0);
	return mode_list(m, {}, {}, 0, 7000.0);
}

// ======================================================================================================
// Violin: four strings (G3 D4 A4 E5, 328 mm), fingered, bowed (friction curve with stick and slip).
// The string pushes on the bridge; a body made of resonances read from published bridge mobilities
// (B1-, B1+ "signature" modes near 470/540 Hz, the bridge hill near 2.5 kHz) turns that force into sound.
// ======================================================================================================
struct ViolinStringSpec { int open; double tension, radius; };
const ViolinStringSpec VIOLIN[4] = { { 55, 44.0, 0.40e-3 }, { 62, 41.0, 0.35e-3 }, { 69, 55.0, 0.30e-3 }, { 76, 77.0, 0.13e-3 } };
const double VIOLIN_L = 0.328;

int violin_string_for(int n) {
	for (int s = 3; s >= 0; --s)
		if (n >= VIOLIN[s].open && (n - VIOLIN[s].open <= 6 || (s == 3 && n - VIOLIN[s].open <= 17))) return s;
	return 0;
}

ModalModel violin_string(int n, int s, double& L, double& T, double& Z0) {
	const auto& v = VIOLIN[s];
	L = VIOLIN_L * std::pow(2.0, -double(std::max(0, n - v.open)) / 12.0);
	T = v.tension;
	const double mu = T / std::pow(2.0 * VIOLIN_L * note_hz(v.open), 2.0);
	Z0 = std::sqrt(T * mu);
	const strings::String str(L, mu, T, v.radius, { 2e11, 4e7 });
	return strings::modal_model(str, Air(), 2 * PI * 12000.0);
}

ModalModel violin_body() {
	struct R { double hz, Q, mass; };
	const R res[] = { { 275, 12, 0.40 }, { 405, 20, 0.25 }, { 470, 25, 0.06 }, { 540, 25, 0.08 }, { 700, 18, 0.15 },
	                  { 980, 15, 0.12 }, { 1300, 12, 0.10 }, { 1700, 10, 0.10 }, { 2500, 3, 0.012 }, { 3300, 4, 0.03 }, { 4500, 5, 0.06 } };
	std::vector<double> w, a, m;
	for (const auto& r : res) { w.push_back(2 * PI * r.hz); a.push_back(PI * r.hz / r.Q); m.push_back(r.mass); }
	return ModalModel(w, a, m, [](std::size_t, const Point&) { return 1.0; });
}

Stereo violin(int n, double vel, double hold, const double* P) {
	const double beta = P[0], pressure = P[1], blend = P[2];
	const int s = violin_string_for(n);
	double L, T, Z0;
	const ModalModel model = violin_string(n, s, L, T, Z0);
	Instrument ins(RATE);
	const auto p = ins.add_part(model);
	auto& bow = ins.add<Bow>(ins.at(p, { beta * L }), 0.0, 0.0, 0.8, 0.3, 0.1, 0.0, hold + 0.05);
	const double dx = 0.002;
	ins.add_pickup(ins.at(p, { dx }), Measure::Displacement, T / dx);  // force on the bridge [N]
	ModalBank body(violin_body(), 1.0 / RATE);
	const std::size_t bp = body.add_point({});
	const double v = 0.10 + 0.25 * vel;
	const double Z0A = VIOLIN[2].tension / (2.0 * VIOLIN_L * 440.0);  // sqrt(T mu) of the open A string
	const double N = 0.08 * (v / 0.15) * std::pow(0.1 / beta, 1.5) * (Z0 / Z0A) * pressure;
	const double length = hold + 1.2;
	std::vector<float> mono(samples(length));
	double vprev = 0.0;
	for (std::size_t k = 0; k < mono.size(); ++k) {
		const double t = double(k) / RATE;
		double env = std::min(1.0, t / 0.08);
		if (t > hold) env *= std::max(0.0, 1.0 - (t - hold) / 0.04);
		bow.set_speed(v * env);
		bow.set_force(N * env);
		ins.step();
		const double F = ins.output(0);
		body.apply_force(bp, F);
		body.step();
		const double vb = body.velocity(bp);
		const double radiated = (vb - vprev) * RATE;  // a small body radiates like its acceleration
		vprev = vb;
		mono[k] = float(blend * radiated * 1e-3 + (1.0 - blend) * F * 0.05);
	}
	Stereo out;
	pan(mono, n, 0.3, out);
	scale(out, 4.0);
	return out;
}

std::vector<Mode> violin_modes(int n, const double* P) {
	const int s = violin_string_for(n);
	double L, T, Z0;
	const ModalModel str = violin_string(n, s, L, T, Z0);  // sets L first
	auto a = mode_list(str, { P[0] * L }, { 0.002 }, 0, 12000.0);
	auto b = mode_list(violin_body(), {}, {}, 1, 12000.0);
	a.insert(a.end(), b.begin(), b.end());
	return a;
}

using RenderFn = Stereo (*)(int, double, double, const double*);
using ModesFn = std::vector<Mode> (*)(int, const double*);
struct Entry { InstrumentInfo info; RenderFn render; ModesFn modes; };

const std::vector<Entry>& entries() {
	static const std::vector<Entry> e = {
		{ { "piano", "Grand Piano", "Keys", 33, 96, false, 0.6,
		    { { "Hammer hardness", "x", 0.3, 3.0, 1.0 }, { "Strike point", "of length", 0.06, 0.2, 0.125 }, { "Unison detune", "cents", 0.0, 3.0, 0.6 } },
		    "Stiff steel strings (wound in the bass), three per note above A#2, tuned by tension and length scaling from Chaigne & Askenfelt's C4; "
		    "felt hammers with their nonlinear force law; the bridge force is the output. Inharmonicity, hammer brightness with velocity and unison "
		    "beating come from the physics." }, piano, piano_modes },
		{ { "guitar", "Classical Guitar", "Strings", 40, 83, false, 2.5,
		    { { "Pluck point", "of length", 0.05, 0.3, 0.15 }, { "String direct", "mix", 0.0, 1.0, 0.35 }, { "String damping", "x", 0.5, 2.5, 1.0 } },
		    "Nylon strings on a 650 mm scale, each joined at the saddle to a braced spruce top computed by finite elements (clamped edge, sound hole, "
		    "fan bracing). Two microphones 0.5 m away hear the top's 86 modes; the string's own motion can be mixed in." }, guitar, guitar_modes },
		{ { "marimba", "Marimba", "Mallets", 45, 96, false, 2.5,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.45 }, { "Strike point", "of length", 0.2, 0.5, 0.38 }, { "Wood loss", "eta", 0.003, 0.02, 0.008 } },
		    "Rosewood bars with a parabolic undercut; every bar's length and arch depth were solved with a finite-element Timoshenko beam so the first "
		    "overtone is exactly two octaves up (the top four bars cannot reach it and keep the deepest arch). Hung on cords at the nodes." }, marimba, marimba_modes },
		{ { "glock", "Glockenspiel", "Mallets", 79, 108, false, 4.0,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.7 }, { "Strike point", "of length", 0.3, 0.5, 0.45 }, { "Steel loss", "eta", 5e-5, 1e-3, 2e-4 } },
		    "Steel bars 32 x 8 mm, free at both ends; exact Timoshenko modes, length solved per note. Overtones at about 2.7x and 5.2x: the bright, "
		    "bell-like inharmonic spectrum of the real instrument." }, glockenspiel, glock_modes },
		{ { "timpani", "Timpani", "Drums", 38, 57, false, 4.0,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.4 }, { "Strike radius", "of radius", 0.5, 0.92, 0.75 }, { "Head loss", "eta", 2e-4, 4e-3, 1e-3 } },
		    "Mylar heads loaded by the air on both faces and by the kettle's air spring; tension solved so the (1,1) mode is the note. Air loading pulls "
		    "the overtones toward 1 : 1.5 : 2 : 2.5, which gives the drum its pitch. Two overhead microphones." }, timpani, timpani_modes },
		{ { "clarinet", "Clarinet", "Winds", 50, 84, true, 0.35,
		    { { "Reed opening", "zeta", 0.25, 0.5, 0.35 }, { "Breath", "x", 0.2, 1.6, 1.0 }, { "Mouthpiece mix", "", 0.0, 1.0, 0.2 } },
		    "A single reed (quasi-static valve) on a cylindrical bore whose length is solved per note; the impedance peaks of the bore are its modes. "
		    "Odd harmonics dominate inside; the open end radiates to a microphone 1 m away. Sounds only above the blowing threshold." }, clarinet, clarinet_modes },
		{ { "violin", "Violin", "Strings", 55, 93, true, 1.2,
		    { { "Bow position", "of length", 0.05, 0.2, 0.1 }, { "Bow force", "x", 0.4, 2.0, 1.0 }, { "Body", "mix", 0.0, 1.0, 0.8 } },
		    "Four strings, fingered, driven by a bow with stick-slip friction (Helmholtz motion); the force on the bridge drives a body built from the "
		    "resonances of published bridge mobility measurements, heard as radiated sound." }, violin, violin_modes },
	};
	return e;
}

std::string escape(const char* s) {
	std::string o;
	for (const char* p = s; *p; ++p) { if (*p == '"' || *p == '\\') o += '\\'; o += *p; }
	return o;
}

} // namespace

const std::vector<InstrumentInfo>& catalogue() {
	static std::vector<InstrumentInfo> c = [] {
		std::vector<InstrumentInfo> v;
		for (const auto& e : entries()) v.push_back(e.info);
		return v;
	}();
	return c;
}

std::string catalogue_json() {
	std::ostringstream o;
	o << "[";
	bool first = true;
	for (const auto& i : catalogue()) {
		if (!first) o << ",";
		first = false;
		o << "{\"id\":\"" << i.id << "\",\"name\":\"" << escape(i.name) << "\",\"family\":\"" << i.family << "\",\"lowest\":" << i.lowest
		  << ",\"highest\":" << i.highest << ",\"sustained\":" << (i.sustained ? "true" : "false") << ",\"tail\":" << i.tail
		  << ",\"about\":\"" << escape(i.about) << "\",\"params\":[";
		for (std::size_t k = 0; k < i.params.size(); ++k) {
			const auto& p = i.params[k];
			o << (k ? "," : "") << "{\"name\":\"" << escape(p.name) << "\",\"unit\":\"" << escape(p.unit) << "\",\"lo\":" << p.lo << ",\"hi\":" << p.hi
			  << ",\"def\":" << p.def << "}";
		}
		o << "]}";
	}
	o << "]";
	return o.str();
}

// Radiation patterns from the parts each instrument is built from (power-normalized, so the track level
// is the instrument's sound power and the pattern decides where it goes):
const Radiation& radiation(int instrument) {
	using namespace audphys::room;
	static const std::vector<Radiation> r = [] {
		const double deg = PI / 180.0;
		std::vector<Radiation> v;
		// soundboards and tops: discs whose beam stops narrowing once they break into zones (ka <= 3)
		v.push_back({ piston(0.45, {}, 3.0).normalized(), 15 * deg,
		              "Soundboard under an open lid (a 45 cm board, tilted 15 degrees up toward the open side): close to omni in the bass, a broad forward lobe above about 400 Hz." });
		v.push_back({ piston(0.17, {}, 3.0).normalized(), 0.0, "The top plate (a 17 cm board facing forward): omni in the bass, a broad forward lobe above about 1 kHz." });
		v.push_back({ dipole().normalized(), 0.0, "Bare bars vibrating up and down: a dipole, loud above and below, silent edge-on (no resonator tubes are modelled)." });
		v.push_back({ dipole().normalized(), 0.0, "Bare steel bars: a dipole, loud above and below, silent edge-on." });
		v.push_back({ piston(0.36).normalized(), 90 * deg, "The head faces the ceiling (a 36 cm disc): the higher the partial, the more it goes up rather than sideways." });
		v.push_back({ piston(0.0075).normalized(), -40 * deg, "The open end of the bore (7.5 mm radius) points down and forward: nearly omni at every pitch, as this bore has no bell." });
		v.push_back({ piston(0.09, {}, 3.0).normalized(), 50 * deg, "The top plate faces up and forward under the chin (a 9 cm board): omni low down, upward and forward above about 2 kHz." });
		return v;
	}();
	return r.at(std::size_t(instrument));
}

Stereo render(int instrument, int note, double velocity, double hold, const double* params) {
	const auto& e = entries().at(std::size_t(instrument));
	note = std::clamp(note, e.info.lowest, e.info.highest);
	double p[MAX_PARAMS];
	for (std::size_t k = 0; k < MAX_PARAMS; ++k)
		p[k] = k < e.info.params.size() ? std::clamp(params ? params[k] : e.info.params[k].def, e.info.params[k].lo, e.info.params[k].hi) : 0.0;
	return e.render(note, clamp01(velocity), std::max(hold, 0.02), p);
}

std::vector<Mode> modes(int instrument, int note, const double* params) {
	const auto& e = entries().at(std::size_t(instrument));
	note = std::clamp(note, e.info.lowest, e.info.highest);
	double p[MAX_PARAMS];
	for (std::size_t k = 0; k < MAX_PARAMS; ++k)
		p[k] = k < e.info.params.size() ? std::clamp(params ? params[k] : e.info.params[k].def, e.info.params[k].lo, e.info.params[k].hi) : 0.0;
	return e.modes(note, p);
}

} // namespace daw
