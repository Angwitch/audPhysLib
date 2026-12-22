#include "instruments.hpp"
#include "tables.hpp"

#include "audphys/audphys.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <map>
#include <memory>
#if !defined(__wasm__)
#include <mutex>
#endif
#include <numbers>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace daw {

using namespace audphys;

namespace {

const double PI = std::numbers::pi;

// Results worth keeping (tunings, designs) live in caches shared by every thread that renders: the
// desktop studio renders notes on several threads at once. In the WebAssembly build there are no
// threads (each browser worker has its own copy), so the lock does nothing there.
#if defined(__wasm__)
struct Mutex { void lock() {} void unlock() {} };
#else
using Mutex = std::mutex;
#endif
struct Guard {
	explicit Guard(Mutex& m) : m(m) { m.lock(); }
	~Guard() { m.unlock(); }
	Guard(const Guard&) = delete;
	Guard& operator=(const Guard&) = delete;
	Mutex& m;
};
template<class K, class V> class Cache {
public:
	explicit Cache(std::size_t limit) : limit(limit) {}
	std::optional<V> find(const K& k) {
		Guard g(m);
		const auto it = map.find(k);
		if (it == map.end()) return std::nullopt;
		return it->second;
	}
	void store(const K& k, const V& v) {
		Guard g(m);
		if (map.size() >= limit) map.clear();
		map[k] = v;
	}
private:
	Mutex m;
	std::map<K, V> map;
	std::size_t limit;
};
double note_hz(int n) { return signal::note_omega(n) / (2 * PI); }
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
	signal::fade(s.left, RATE, samples(hold), tau);
	signal::fade(s.right, RATE, samples(hold), tau);
}

void scale(Stereo& s, double g) {
	for (auto& v : s.left) v = float(v * g);
	for (auto& v : s.right) v = float(v * g);
}

// Pitch of a note being tuned [Hz]: the strongest peak near f0, in the window [from, from + len] seconds
double peak_hz(const std::vector<float>& y, double f0, double from, double len) {
	return signal::peak_omega(y, RATE, 2 * PI * f0, samples(from), samples(len)) / (2 * PI);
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
// Construction: string length and tension scale the whole stringing; the string's mass per length is
// then solved for the note (as a piano designer picks the wire gauge), so the piano stays in tune.
// ======================================================================================================
struct PianoString { double L, T, mu, r_core, r_out; bool wound; };

PianoString piano_string(int n, double length_scale = 1.0, double tension_scale = 1.0) {
	const double f = note_hz(n);
	PianoString s;
	s.wound = n < 46;
	s.L = std::min(1.45, 0.62 * std::pow(2.0, (60 - n) / 13.3)) * length_scale;     // speaking length
	s.T = (n >= 48 ? 700.0 + 2.0 * (n - 60) : 676.0 + 45.0 * (48 - n)) * tension_scale;  // tension [N]
	// the wire that sounds the note at this length and tension, its stiffness allowed for
	if (s.wound) {
		s.r_core = 0.45e-3 + 0.015e-3 * (46 - n);
		s.mu = strings::stiff_mass_for_pitch(s.L, s.T, 2 * PI * f, 2.0e11, s.r_core);
	} else {
		s.mu = strings::solid_wire_mass_for_pitch(s.L, s.T, 2 * PI * f, 2.0e11, 7850.0);
		s.r_core = std::sqrt(s.mu / (7850.0 * PI));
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

ModalModel piano_model(int n, const PianoString& s, double detune_cents) {
	const double T = s.T * std::pow(2.0, 2.0 * detune_cents / 1200.0);
	const strings::String str(s.L, s.mu, T, s.r_out, { 2.0e11, 1.0 });
	ModalModel m = strings::stiff_modal_model(str, s.r_core, Air(), 2 * PI * std::min(9000.0, 40.0 * note_hz(n) + 2000.0));
	const double b1 = 0.5 * std::pow(note_hz(n) / 262.0, 0.3), b3 = 6.25e-9;
	for (std::size_t k = 0; k < m.count(); ++k) m.set_decay_rate(k, b1 + b3 * m.omega(k) * m.omega(k));
	return m;
}

Stereo piano(int n, double vel, double hold, const double* P, const Expression*) {
	const double hardness = P[0], beta = P[1], detune = P[2];
	const PianoString s = piano_string(n, P[3], P[4]);
	Felt felt = piano_hammer(n);
	felt.mass *= P[6];
	const double speed = 0.4 + 4.6 * vel * vel;
	const int choice = int(std::lround(P[5]));
	const int unison = choice == 0 ? 1 : (choice == 1 || s.wound ? 2 : 3);
	Instrument ins(RATE);
	for (int u = 0; u < unison; ++u) {
		const double cents = unison == 3 ? (u - 1) * detune : (unison == 2 ? (u == 0 ? -0.5 : 0.5) * detune : 0.0);
		const auto p = ins.add_part(piano_model(n, s, cents));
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

// ======================================================================================================
// Classical guitar: nylon strings (approximate D'Addario EJ45 tensions) on a 650 mm scale, each free at
// the bridge end and joined there to the braced spruce top (finite elements, tables.cpp). Sound: two
// microphones 0.5 m in front of the top, hearing every top mode, plus (blend) the string's own motion.
// Construction: string tension, scale length, the top's wood and thickness. The top's modes are scaled
// from the table (a plate whose thickness, stiffness and density change uniformly keeps its mode shapes:
// frequencies go as h sqrt(E / rho), modal masses as rho h, static compliance as 1 / (E h^3)).
// ======================================================================================================
struct GuitarStringSpec { int open; double tension, radius; bool wound; };
const GuitarStringSpec GUITAR[6] = {
	{ 40, 69.9, 0.55e-3, true }, { 45, 69.7, 0.45e-3, true }, { 50, 69.1, 0.37e-3, true },
	{ 55, 57.8, 0.51e-3, false }, { 59, 57.4, 0.41e-3, false }, { 64, 72.2, 0.36e-3, false } };
// Open-string tension corrections measured with render_check at the default build [cents]: the top pulls
// each string slightly flat. They calibrate the computed pull (guitar_tension below).
const double GUITAR_TUNE[6] = { 8.75, 51.87, -2.37, 1.57, 14.73, 2.60 };

struct GuitarBuild {
	double tension = 1.0, scale = 0.65, thickness = 1.0;
	int wood = 0;  // 0 spruce (the table: E_L 12 GPa, 420 kg/m^3), 1 western red cedar (7.7 GPa, 370 kg/m^3)
	// against the table's top; thickness counts relative to it
	plates::Plate top() const { return wood ? plates::Plate(370.0, 0.37, 7.7e9, thickness) : plates::Plate(420.0, 0.37, 12.0e9, thickness); }
	static plates::Plate table() { return { 420.0, 0.37, 12.0e9, 1.0 }; }
	double freq() const { return plates::frequency_ratio(table(), top()); }
	double mass() const { return plates::mass_ratio(table(), top()); }
	double compliance() const { return plates::compliance_ratio(table(), top()); }
	bool operator<(const GuitarBuild& o) const { return std::tie(tension, scale, thickness, wood) < std::tie(o.tension, o.scale, o.thickness, o.wood); }
};
GuitarBuild guitar_build(const double* P) { GuitarBuild b; b.tension = P[3]; b.scale = P[4]; b.wood = int(std::lround(P[5])); b.thickness = P[6]; return b; }

int guitar_string_for(int n) {
	for (int s = 5; s >= 0; --s)
		if (n >= GUITAR[s].open && (n - GUITAR[s].open <= 4 || (s == 5 && n - GUITAR[s].open <= 19))) return s;
	return 0;
}

// Compliance of the top at saddle s for a force at angular frequency w (no losses): the modes in the
// table plus the static compliance they leave out
double guitar_top_compliance(int s, double w, const GuitarBuild& b) {
	using namespace tables;
	double c = guitar_compliance[s * GUITAR_SADDLES + s] * b.compliance();
	for (int k = 0; k < guitar_body_count; ++k) {
		const double phi = guitar_body[k].phi[s], m = guitar_body[k].mass * b.mass(), wk = guitar_body[k].omega * b.freq();
		c += phi * phi / (m * (wk * wk - w * w)) - phi * phi / (m * wk * wk);
	}
	return c;
}

// Pitch of a string fixed at the nut and resting on the top at saddle s
double guitar_coupled_hz(int s, double L, double T, double mu, const GuitarBuild& b) {
	return strings::frequency_on_support(L, T, mu, [&](double w) { return guitar_top_compliance(s, w, b); }) / (2 * PI);
}

// Tension that puts note n in tune on string s, from the computed pull. Open strings also take the small
// difference between computation and measurement found on the open strings of the default guitar (a
// resonance of the top is close to them).
double guitar_tension_computed(int n, int s, const GuitarBuild& b, double L, double mu) {
	const auto& g = GUITAR[s];
	auto cents = [&](double T) { return 1200.0 * std::log2(guitar_coupled_hz(s, L, T, mu, b) / note_hz(n)); };
	static const std::array<double, 6> offset = [] {
		std::array<double, 6> o{};
		const GuitarBuild d;
		for (int k = 0; k < 6; ++k) {
			const double m0 = strings::mass_for_pitch(d.scale, GUITAR[k].tension, 2 * PI * note_hz(GUITAR[k].open));
			o[std::size_t(k)] = 1200.0 * std::log2(guitar_coupled_hz(k, d.scale, GUITAR[k].tension * std::pow(2.0, 2.0 * GUITAR_TUNE[k] / 1200.0), m0, d) /
			                                       note_hz(GUITAR[k].open));
		}
		return o;
	}();
	const double target = n == g.open ? offset[std::size_t(s)] : 0.0;
	double T = g.tension * b.tension;  // a rigid top would need exactly the set's tension
	for (int it = 0; it < 40; ++it) {
		const double e = cents(T) - target;
		if (std::abs(e) < 1e-3) break;
		T *= std::pow(2.0, -2.0 * e / 1200.0);
	}
	return T;
}

// Stopped length and mass per length (one gauge per string, chosen for the open note at the set's tension)
void guitar_geometry(int n, int s, const GuitarBuild& b, double& L, double& mu) {
	const auto& g = GUITAR[s];
	L = b.scale * std::pow(2.0, -double(std::max(0, n - g.open)) / 12.0);
	mu = strings::mass_for_pitch(b.scale, g.tension * b.tension, 2 * PI * note_hz(g.open));
}

ModalModel guitar_string(int s, double damping, double L, double mu, double T) {
	const double eta = (GUITAR[s].wound ? 8e-4 : 4e-4) * damping;
	const strings::String str(L, mu, T, GUITAR[s].radius, { 5e9, 5e9 * eta });
	return strings::modal_model(str, Air(), 2 * PI * 8000.0, strings::End::Free, strings::End::Fixed);  // x = 0 at the bridge
}

Stereo guitar_play(int n, int s, double T, const GuitarBuild& b, const double* P, double vel, double hold, double seconds);

// Near a resonance of the top the computed pull is only approximate, so the note is then tuned as a
// player would: plucked, its pitch measured, the tension corrected (at most twice; the result is kept)
double guitar_tension(int n, int s, const GuitarBuild& b) {
	static Cache<std::pair<int, GuitarBuild>, double> cache(2000);
	const auto key = std::make_pair(n, b);
	if (const auto hit = cache.find(key)) return *hit;
	double L, mu;
	guitar_geometry(n, s, b, L, mu);
	double T = guitar_tension_computed(n, s, b, L, mu);
	const double play[MAX_PARAMS] = { 0.15, 0.35, 1.0, b.tension, b.scale, double(b.wood), b.thickness, 0.0 };
	const double f = note_hz(n);
	double Tprev = 0.0, fprev = 0.0;
	for (int step = 0; step < 2; ++step) {
		const double fm = peak_hz(guitar_play(n, s, T, b, play, 0.8, 0.5, 0.7).left, f, 0.05, 0.6);
		if (!(std::abs(1200.0 * std::log2(fm / f)) > 0.2)) break;
		const double next = step == 0 || std::abs(fm - fprev) < 1e-9 ? T * (f / fm) * (f / fm)
		                                                              : T + (f - fm) * (T - Tprev) / (fm - fprev);
		Tprev = T;
		fprev = fm;
		T = next;
	}
	cache.store(key, T);
	return T;
}

ModalModel guitar_top(const GuitarBuild& b) {
	using namespace tables;
	std::vector<double> w, a, m;
	// the tables carry a loss factor of 0.015; a finished, varnished top measures Q ~ 15-40, so 0.035 is used
	for (int k = 0; k < guitar_body_count; ++k) {
		w.push_back(guitar_body[k].omega * b.freq());
		a.push_back(guitar_body[k].decay * 0.035 / 0.015 * b.freq());
		m.push_back(guitar_body[k].mass * b.mass());
	}
	ModalModel model(w, a, m, [](std::size_t n, const Point& p) {
		const int k = int(std::lround(p.x));
		return (k >= 0 && k < GUITAR_SADDLES) ? guitar_body[n].phi[k] : 0.0;
	});
	const double cs = b.compliance();
	model.set_static_compliance([cs](const Point& p, const Point& q) {
		const int i = int(std::lround(p.x)), j = int(std::lround(q.x));
		return guitar_compliance[i * GUITAR_SADDLES + j] * cs;
	});
	return model;
}

// The top's sound at the two microphones, from the table. A scaled top moves its modes to other frequencies.
std::shared_ptr<const acoustics::Radiator> guitar_field(double freq_scale) {
	using acoustics::Complex;
	std::vector<Point> places;
	for (const auto& m : tables::guitar_mic) places.push_back({ m[0], m[1], m[2] });
	std::vector<std::vector<acoustics::StoredField::Sound>> sound;
	for (int n = 0; n < tables::guitar_body_count; ++n) {
		sound.emplace_back();
		for (int c = 0; c < 2; ++c) {
			const double* f = tables::guitar_body[n].field[c];
			sound.back().push_back({ Complex(f[0], f[1]), { Complex(f[2], f[3]), Complex(f[4], f[5]), Complex(f[6], f[7]) } });
		}
	}
	const Point centre{ tables::guitar_centre[0], tables::guitar_centre[1], tables::guitar_centre[2] };
	return std::make_shared<acoustics::StoredField>(std::move(places), std::move(sound), centre, freq_scale);
}

Stereo guitar_play(int n, int s, double T, const GuitarBuild& b, const double* P, double vel, double hold, double seconds) {
	const double where = P[0], blend = P[1], damping = P[2];
	double L, mu;
	guitar_geometry(n, s, b, L, mu);
	Instrument ins(RATE);
	const auto str = ins.add_part(guitar_string(s, damping, L, mu, T));
	const auto body = ins.add_part(guitar_top(b));
	ins.connect(ins.at(str, { 0.0 }), ins.at(body, { double(s), 0, 0 }));
	ins.set_radiator(body, guitar_field(b.freq()));
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { tables::guitar_mic[c][0], tables::guitar_mic[c][1], tables::guitar_mic[c][2] };
		mic.self_noise_dba = -60.0;
		mic.seed = unsigned(7 + c);
		ins.add_microphone(mic, std::size_t(c));
		ins.add_pickup(ins.at(str, { 0.03 * L }), Measure::Velocity, 0.02 * blend, std::size_t(c));
	}
	ins.pluck(ins.at(str, { where * L }), (0.4 + 2.6 * vel) * 1e-3);
	auto y = ins.render(samples(seconds));
	Stereo out = from_channels(y);
	damp(out, hold, 0.08);
	scale(out, 0.9);
	return out;
}

Stereo guitar(int n, double vel, double hold, const double* P, const Expression*) {
	const GuitarBuild b = guitar_build(P);
	const int s = guitar_string_for(n);
	return guitar_play(n, s, guitar_tension(n, s, b), b, P, vel, hold, hold + 2.5);
}

// ======================================================================================================
// Marimba: rosewood bars whose length and arch depth were found by root searches over a finite-element
// Timoshenko beam (generate_tables.cpp) so that f1 is the note and f2 = 4 f1. Hung on cords at the
// fundamental's nodes (2 kN/m springs), struck by a mallet; the end of the bar is heard.
// Construction: the wood and the bar width. A Timoshenko bar keeps its frequencies when every length
// is multiplied by lambda and sqrt(E / rho) by lambda too, so a bar of another wood is the rosewood bar
// scaled by lambda = sqrt((E / rho) / (E / rho)_rosewood): same pitch, same 4 : 1 overtone. The width
// does not change the bending frequencies at all; it changes the bar's mass.
// ======================================================================================================
struct Wood { double E, G, density; };
const Wood MARIMBA_WOOD[2] = { { 2.0e10, 1.5e9, 1050.0 },        // Honduras rosewood
                               { 1.17e10, 0.8775e9, 745.0 } };   // African padauk (same E / G)

const tables::MarimbaBar& marimba_bar(int n) {
	for (int k = 0; k < tables::marimba_count; ++k) if (tables::marimba[k].note == n) return tables::marimba[k];
	throw std::invalid_argument("marimba: note out of range");
}

double marimba_lambda(int wood) {
	const Wood& w = MARIMBA_WOOD[wood], &r = MARIMBA_WOOD[0];
	return bars::same_pitch_scale(r.E, r.density, w.E, w.density);
}

ModalModel marimba_model(int n, double eta, int wood, double width) {
	static Cache<std::tuple<int, int, long>, ModalModel> cache(200);
	const auto key = std::make_tuple(n, wood, std::lround(width * 1e4));
	std::optional<ModalModel> model = cache.find(key);
	if (!model) {
		const auto& b = marimba_bar(n);
		const Wood& wd = MARIMBA_WOOD[wood];
		const double lam = marimba_lambda(wood);
		fem::Beam beam;
		beam.length = b.length * lam; beam.E = wd.E; beam.G = wd.G; beam.density = wd.density;
		const double L = beam.length, d = b.depth * lam, w = b.width * lam * width, t = b.thickness * lam;
		beam.section = [=](double x) {
			const double u = (x - 0.5 * L) / (0.25 * L);
			return fem::Section::rectangle(w, std::abs(u) < 1.0 ? t - d * (1.0 - u * u) : t);
		};
		const double node = 0.224 * L;
		beam.supports = { { { node, 0, 0 }, 2000.0 }, { { L - node, 0, 0 }, 2000.0 } };
		model = fem::modal_model(beam, 2 * PI * 12000.0, 0.0);
		cache.store(key, *model);
	}
	model->set_loss_factor(eta);
	return *model;
}

Stereo marimba(int n, double vel, double, const double* P, const Expression*) {
	const double hard = P[0], where = P[1], eta = P[2];
	const int wood = int(std::lround(P[3]));
	const double L = marimba_bar(n).length * marimba_lambda(wood);
	Instrument ins(RATE);
	const auto p = ins.add_part(marimba_model(n, eta, wood, P[4]));
	ins.add<Mallet>(ins.at(p, { where * L }), 0.0, 0.004 + 0.03 * vel, lerp(2.5e-3, 0.35e-3, hard));
	ins.add_pickup(ins.at(p, { 0.02 * L }), Measure::Velocity);
	auto y = ins.render(samples(n < 60 ? 2.5 : 1.8));  // struck: the key's hold time does not matter
	signal::highpass(y[0], RATE, 2 * PI * 60.0);  // a bar bouncing on its cords
	Stereo out;
	pan(y[0], n, 0.8, out);
	scale(out, 1.2);
	return out;
}

// ======================================================================================================
// Glockenspiel: steel bars 32 x 8 mm, free-free (exact Timoshenko modes), length found per note by a
// root search; struck near the middle with a hard mallet. Construction: the metal and the bar's
// cross-section; the length search retunes every bar.
// ======================================================================================================
struct Metal { double E, nu, density; };
const Metal GLOCK_METAL[3] = { { 2.0e11, 0.30, 7850.0 },    // steel
                               { 6.9e10, 0.33, 2700.0 },    // aluminium
                               { 1.0e11, 0.34, 8500.0 } };  // brass

struct GlockBuild {
	int metal = 0;
	double thickness = 0.008, width = 0.032;
	bool operator<(const GlockBuild& o) const { return std::tie(metal, thickness, width) < std::tie(o.metal, o.thickness, o.width); }
};
GlockBuild glock_build(const double* P) { return { int(std::lround(P[3])), P[4] * 1e-3, P[5] * 1e-3 }; }

bars::Bar glock_bar(double L, const GlockBuild& g) {
	const Metal& m = GLOCK_METAL[g.metal];
	const double b = g.width, h = g.thickness;
	return bars::Bar::isotropic(L, b * h, b * h * h * h / 12.0, m.E, m.nu, m.density, 5.0 / 6.0);
}

double glock_length(int n, const GlockBuild& g) {
	static Cache<std::pair<int, GlockBuild>, double> cache(2000);
	const auto key = std::make_pair(n, g);
	if (const auto hit = cache.find(key)) return *hit;
	const double f = note_hz(n);
	const double L = brent([f, &g](double L) {
		bars::BarModes m(glock_bar(L, g), bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 2 * PI * 4.0 * f);
		return (m.count() ? m.omega(0) / (2 * PI) : 1e6) - f;
	}, 0.015, 0.6, 1e-10, std::size_t(200));
	cache.store(key, L);
	return L;
}

Stereo glockenspiel(int n, double vel, double, const double* P, const Expression*) {
	const double hard = P[0], where = P[1], eta = P[2];
	const GlockBuild g = glock_build(P);
	const double L = glock_length(n, g);
	Instrument ins(RATE);
	const auto p = ins.add_part(bars::modal_model(glock_bar(L, g), bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 2 * PI * 20000.0, eta));
	ins.add<Mallet>(ins.at(p, { where * L }), 0.0, 0.002 + 0.012 * vel, lerp(0.9e-3, 0.12e-3, hard));
	ins.add_pickup(ins.at(p, { 0.03 * L }), Measure::Velocity);
	auto y = ins.render(samples(4.0));
	Stereo out;
	pan(y[0], n, 0.7, out);
	scale(out, 8.0 * std::pow(2.0, (n - 79) / 24.0));  // evened out: small top bars are quieter
	return out;
}

// ======================================================================================================
// Timpani: air-loaded heads (air on both faces, closed kettle of volume 1.2 pi a^3); tension per note
// solved so the (1,1) mode, the pitch, is the note. 80 cm drum for D2-B2, 64 cm for C3-A3. Heard by
// two microphones 1.2 m above the head.
// Construction: drum size, kettle volume and head weight. The standard drums come from tables.cpp; any
// other drum is designed here the same way (tension root search over the air-loaded modes, then the
// sound of each mode at the microphones), which takes a few seconds per note the first time.
// ======================================================================================================
// A sound known at two microphones' places
std::shared_ptr<const acoustics::Radiator> two_places(const std::vector<std::array<std::complex<double>, 2>>& sound, Point a, Point b) {
	std::vector<std::vector<acoustics::StoredField::Sound>> s;
	for (const auto& m : sound) s.push_back({ { m[0] }, { m[1] } });
	return std::make_shared<acoustics::StoredField>(std::vector<Point>{ a, b }, std::move(s));
}

struct TimpaniDesign { double radius = 0.0, tension = 0.0; std::vector<tables::TimpaniMode> modes; };

const tables::TimpaniNote& timpani_note(int n) {
	for (int k = 0; k < tables::timpani_count; ++k) if (tables::timpani[k].note == n) return tables::timpani[k];
	throw std::invalid_argument("timpani: note out of range");
}

TimpaniDesign timpani_design(int n, double size, double kettle, double head) {
	const bool standard = std::abs(size - 1.0) < 1e-9 && std::abs(kettle - 1.0) < 1e-9 && std::abs(head - 1.0) < 1e-9;
	TimpaniDesign d;
	if (standard) {
		const auto& tn = timpani_note(n);
		d.radius = tn.radius;
		d.tension = tn.tension;
		d.modes.assign(tables::timpani_modes + tn.first, tables::timpani_modes + tn.first + tn.count);
		return d;
	}
	static Cache<std::tuple<int, long, long, long>, TimpaniDesign> cache(60);
	const auto key = std::make_tuple(n, std::lround(size * 1e4), std::lround(kettle * 1e4), std::lround(head * 1e4));
	if (auto hit = cache.find(key)) return *hit;
	// as generate_tables.cpp, with the drum scaled
	const Air air;
	const double a = (n <= 47 ? 0.40 : 0.32) * size, sigma = 0.262 * head, V = 1.2 * PI * a * a * a * kettle;
	const double target = 2 * PI * note_hz(n);
	auto w11 = [&](double T) {
		const auto ml = membranes::air_loaded_modes(membranes::CircularMembrane(a, T, sigma), air, 1.6 * target, 1e-3, V, 2);
		for (const auto& md : ml) if (md.m == 1 && md.n == 1) return md.omega;
		return 1e9;
	};
	const double T = brent([&](double t) { return w11(t) - target; }, 100.0, 1e5, 1e-6, std::size_t(200));
	const auto ml = membranes::air_loaded_modes(membranes::CircularMembrane(a, T, sigma), air, std::min(2 * PI * 1600.0, 14.0 * target), 1e-3, V, 2);
	d.radius = a;
	d.tension = T;
	for (const auto& md : ml) {
		tables::TimpaniMode t{ int(md.m), md.j, md.omega, md.decay_rate, md.modal_mass, {} };
		const ModalModel one = membranes::modal_model(std::vector<membranes::AirLoadedMode>{ md }, a);
		acoustics::BaffledCircle rad(one, a, Point{ 0, 0, 0 }, air);
		for (int c = 0; c < 2; ++c) {
			acoustics::Complex p;
			std::array<acoustics::Complex, 3> g;
			rad.field(0, md.omega, { c ? 0.4 : -0.4, 0.0, 1.2 }, p, g);
			t.mic[c][0] = p.real();
			t.mic[c][1] = p.imag();
		}
		d.modes.push_back(t);
	}
	cache.store(key, d);
	return d;
}

// The mallet strikes on the x axis and both microphones lie in the plane y = 0, so the sin partner of
// every mode is neither excited nor heard: only the cos partners are kept (half the work)
ModalModel timpani_model(const TimpaniDesign& d, double eta) {
	std::vector<double> w, a, m;
	std::vector<std::pair<int, double>> shape;
	for (const auto& t : d.modes) {
		// the designs used a head loss factor of 1e-3: swap it for eta, keep the radiation damping
		w.push_back(t.omega);
		a.push_back(t.decay + 0.5 * (eta - 1e-3) * t.omega);
		m.push_back(t.mass);
		shape.push_back({ t.m, t.j });
	}
	const double R = d.radius;
	return ModalModel(w, a, m, [shape, R](std::size_t i, const Point& p) {
		const double r = std::hypot(p.x, p.y);
		if (r > R) return 0.0;
		return special::bessel(double(shape[i].first), shape[i].second * r / R) * std::cos(shape[i].first * std::atan2(p.y, p.x));
	});
}

Stereo timpani(int n, double vel, double, const double* P, const Expression*) {
	const double hard = P[0], where = P[1], eta = P[2];
	const TimpaniDesign d = timpani_design(n, P[3], P[4], P[5]);
	Instrument ins(RATE);
	const auto p = ins.add_part(timpani_model(d, eta));
	// the head's sound at the two microphones, computed once per mode with the design (the Rayleigh integral is slow)
	std::vector<std::array<std::complex<double>, 2>> sound;
	for (const auto& md : d.modes) sound.push_back({ std::complex<double>(md.mic[0][0], md.mic[0][1]), std::complex<double>(md.mic[1][0], md.mic[1][1]) });
	ins.set_radiator(p, two_places(sound, { -0.4, 0.0, 1.2 }, { 0.4, 0.0, 1.2 }));
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { c ? 0.4 : -0.4, 0.0, 1.2 };
		mic.self_noise_dba = -60.0;
		ins.add_microphone(mic, std::size_t(c));
	}
	ins.add<Mallet>(ins.at(p, { where * d.radius, 0.0, 0.0 }), 0.0, 0.03 + 0.25 * vel * vel, lerp(6e-3, 1.4e-3, hard));
	auto y = ins.render(samples(4.0));
	Stereo out = from_channels(y);
	scale(out, 0.6);
	return out;
}

// ======================================================================================================
// Cymbal: a thin bronze shell, free at its rim and at its centre hole (it hangs loosely on felts), solved
// on its profile (fem::round_modes): a shallow bow with a raised bell in the middle, half as thick again at
// the centre as at the edge. A cymbal has no one pitch, so the keys choose its size: 22 inches at the lowest key,
// each key a semitone smaller, down to 8 inches. A shell scaled by L in every length keeps its mode
// shapes, its frequencies go as 1/L and its modal masses as L^3, so one solve serves every key.
// Heard by two microphones 1 m away, 30 degrees off the axis (fem::far_field).
// Hammering. A perfectly round shell silences nearly all of its treble, as neighbouring patches cancel. A real cymbal is
// uneven, which mixes neighbouring modes (uneven_turns): always with the same random numbers, one particular
// cymbal. The unevenness is taken as symmetric about the strike's axis (cos only).
// The model is linear. It has the ring and shimmer of a light or medium stroke; the swelling crash of a
// hard one needs large-amplitude (von Karman) coupling between the modes.
// ======================================================================================================
const double CYMBAL_RADIUS = 0.2794, CYMBAL_TOP = 14000.0;  // 22 inches; highest mode kept [Hz]
const int CYMBAL_LOWEST = 48, CYMBAL_HIGHEST = 65;
const Metal CYMBAL_METAL[3] = { { 1.10e11, 0.34, 8700.0 },   // bell bronze (20% tin)
                                { 1.15e11, 0.34, 8800.0 },   // malleable bronze (8% tin)
                                { 1.00e11, 0.34, 8500.0 } }; // brass

struct CymbalMode { double omega, mass; std::shared_ptr<const fem::RoundMode> shape; std::array<std::complex<double>, 2> sound; };
using CymbalDesign = std::vector<CymbalMode>;  // at 22 inches; sound: pressure at 1 m per unit modal velocity

std::shared_ptr<const CymbalDesign> cymbal_design(int metal, double thickness, double bow) {
	static Cache<std::tuple<int, long, long>, std::shared_ptr<const CymbalDesign>> cache(40);
	const auto key = std::make_tuple(metal, std::lround(thickness * 1e7), std::lround(bow * 1e6));
	if (const auto hit = cache.find(key)) return *hit;
	const double R = CYMBAL_RADIUS;
	const Metal& mt = CYMBAL_METAL[metal];
	const auto profile = [=](double r) {
		const double x = r / R, c = x / 0.3, bell = c < 1.0 ? (1 - c * c) * (1 - c * c) * (1 - c * c) : 0.0;
		return Point{ r, 0.0, bow * (1.0 - x * x) + 0.1 * R * bell };
	};
	const fem::RoundShell shell{ 0.006, R, profile, fem::PlateMaterial::isotropic(mt.E, mt.nu, mt.density),
	                             [=](double r) { return thickness * (1.5 - 0.5 * r / R); } };
	const Air air;
	CymbalDesign d;
	for (const auto& md : fem::round_modes(shell, 2 * PI * CYMBAL_TOP)) {
		const std::complex<double> p = fem::far_field(shell, md, PI / 6.0, air);
		const double n = double(md.waves);  // the microphones' bearings are 0.7 and pi - 0.7
		d.push_back({ md.omega, md.modal_mass, std::make_shared<const fem::RoundMode>(md), { p * std::cos(n * 0.7), p * std::cos(n * (PI - 0.7)) } });
	}
	const auto design = std::make_shared<const CymbalDesign>(std::move(d));
	cache.store(key, design);
	return design;
}

// What a mode needs, for a modal mass of 1: its shape at each of the given points, its sound at the two microphones
struct CymbalVoice { double omega; std::vector<double> at; std::array<std::complex<double>, 2> sound; };
std::vector<CymbalVoice> cymbal_voices(const CymbalDesign& d, const std::vector<Point>& points, double unevenness) {
	std::vector<CymbalVoice> v;
	for (const auto& md : d) {
		const double s = 1.0 / std::sqrt(md.mass);
		std::vector<double> at;
		for (const Point& p : points) at.push_back(s * md.shape->deflection(std::hypot(p.x, p.y)) * std::cos(double(md.shape->waves) * std::atan2(p.y, p.x)));
		v.push_back({ md.omega, std::move(at), { s * md.sound[0], s * md.sound[1] } });
	}
	std::vector<double> w;
	for (const auto& x : v) w.push_back(x.omega);
	for (const ModeTurn& t : uneven_turns(w, unevenness)) {
		for (std::size_t k = 0; k < points.size(); ++k) t.apply(v[t.i].at[k], v[t.j].at[k]);
		for (std::size_t c = 0; c < 2; ++c) t.apply(v[t.i].sound[c], v[t.j].sound[c]);
	}
	return v;
}

Stereo cymbal(int n, double vel, double, const double* P, const Expression*) {
	const double hard = P[0], where = P[1], eta = P[2];
	const auto design = cymbal_design(int(std::lround(P[3])), P[4] * 1e-3, P[5] * 1e-3);
	const double L = std::pow(2.0, (CYMBAL_LOWEST - n) / 12.0);
	// struck on the x axis: the sin partners stay still, so only the cos ones are kept
	std::vector<double> w, a, m, strike;
	std::vector<std::array<std::complex<double>, 2>> sound;
	for (const auto& md : cymbal_voices(*design, { { where * CYMBAL_RADIUS, 0.0, 0.0 } }, P[6])) {
		if (md.omega / L > 2 * PI * CYMBAL_TOP) break;
		w.push_back(md.omega / L);
		a.push_back(0.6 + 0.5 * eta * md.omega / L);  // the felts and the air take a little from every mode
		m.push_back(L * L * L);
		strike.push_back(md.at[0]);
		sound.push_back({ md.sound[0] * L, md.sound[1] * L });  // (area x frequency)
	}
	Instrument ins(RATE);
	const auto p = ins.add_part(ModalModel(w, a, m, [strike](std::size_t i, const Point&) { return strike[i]; }));  // only ever asked at the strike
	ins.set_radiator(p, two_places(sound, { -0.4, 0.3, 0.866 }, { 0.4, 0.3, 0.866 }));
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { c ? 0.4 : -0.4, 0.3, 0.866 };
		mic.self_noise_dba = -60.0;
		ins.add_microphone(mic, std::size_t(c));
	}
	const double contact = 1.5e-3 * std::pow(0.068, hard) * (1.3 - 0.5 * vel);  // yarn 1.5 ms, stick 0.2 ms, metal 0.1 ms; harder strokes are shorter
	ins.add<Mallet>(ins.at(p, { where * CYMBAL_RADIUS * L, 0.0, 0.0 }), 0.0, 0.004 + 0.06 * vel * vel, contact);
	const double seconds = 6.0;
	Stereo out = from_channels(ins.render(samples(seconds)));
	damp(out, seconds - 0.5, 0.08);
	scale(out, 11.0);
	return out;
}

// ======================================================================================================
// Bass drum, snare and toms, assembled from the library: a shell with a head at each end (membranes::TwoHeads, its
// tension solved for the note by tuned_heads), a stick or beater that bounces by itself (Hammer), snare wires
// (Rattle), two or four microphones (HeadsRadiator, Microphone::hears_pushes) and the pitch drop of a stretched
// head (stretch_per_joule, followed every 32 samples with Instrument::retune). Here are only the choices: sizes,
// materials, how it is damped, struck and heard.
// Above the highest mode kept the heads answer like limp sheets (acoustics::point_force_pressure): that sound,
// high-passed where the modes end, is the click of the stick and most of the hiss of the wires.
// ======================================================================================================
const double MYLAR = 1390.0, MYLAR_E = 4.0e9, MYLAR_NU = 0.38;
struct DrumBuild { double radius, depth, struck, other, ratio; };  // [m]; the heads' mass [kg/m^2]; tension of the other head / the struck one's
struct DrumStroke {
	double mass, stiffness, exponent, speed, where;  // the stick or beater; where it lands (of the radius)
	double muffling, loss;                           // [1/s] on every mode; the heads' loss factor
	double second;                                   // level of the microphone on the other side, polarity turned
	double drop;                                     // pitch drop, 1 = as computed
	double wires;                                    // tension of the snare wires: 0 = thrown off
	double seconds, level;
	// a bass drum: heard from the front, with both microphones close; a pillow [1/s]; the least time the pitch drop takes [s]
	bool bass = false;
	double pillow = 0.0, drop_time = 0.0;
};

std::shared_ptr<const membranes::TwoHeads> drum_heads(const DrumBuild& b, double hz, bool both) {
	static Cache<std::tuple<long, long, long, long, long, long, bool>, std::shared_ptr<const membranes::TwoHeads>> cache(60);
	const auto key = std::make_tuple(std::lround(b.radius * 1e6), std::lround(b.depth * 1e6), std::lround(b.struck * 1e6), std::lround(b.other * 1e6),
	                                 std::lround(b.ratio * 1e6), std::lround(hz * 1e4), both);
	if (const auto hit = cache.find(key)) return *hit;
	const double j_max = b.other < 0.2 ? 28.0 : 36.0;  // the snare needs fewer modes: the wires' hiss is the limp sheet's
	const auto heads = std::make_shared<const membranes::TwoHeads>(membranes::tuned_heads(b.radius, b.depth, b.struck, b.other, b.ratio, 2 * PI * hz, Air(), j_max, both));
	cache.store(key, heads);
	return heads;
}

Stereo drum(const DrumBuild& b, double hz, const DrumStroke& s) {
	const double R = b.radius, w0 = 2 * PI * hz;
	const auto heads = drum_heads(b, hz, s.wires > 0.0);
	ModalModel model = membranes::modal_model(*heads, s.loss);
	for (std::size_t n = 0; n < model.count(); ++n) {
		const auto& md = heads->modes()[n];
		// A pillow is a lossy cushion, lossier the higher the pitch, touching the heads from 0.7 to 0.95 of the radius. It
		// takes from each mode by its motion there: little from the lowest, which hardly moves near the rim, much
		// from the overtones.
		const double pillow = s.pillow > 0.0 ? s.pillow * heads->ring_motion(n, 0.7 * R, 0.95 * R) * std::pow(md.omega / w0, 1.5) : 0.0;
		model.set_decay_rate(n, model.decay_rate(n) + s.muffling * (md.share[0] + 0.5 * md.share[1]) + pillow);
	}
	Instrument ins(RATE);
	const auto part = ins.add_part(model);
	ins.set_radiator(part, std::make_shared<membranes::HeadsRadiator>(*heads, Air(), s.bass));
	// a pair 1 m from the head on one side, and a pair on the other with the polarity turned, as an engineer would
	const double up = 0.866 + 0.5 * b.depth, first = s.bass ? -1.0 : 1.0;
	acoustics::Microphone mic;
	mic.self_noise_dba = -60.0;
	mic.hears_pushes = true;
	for (int c = 0; c < 2; ++c)
		for (int side = 0; side < (s.second > 0.0 ? 2 : 1); ++side) {
			mic.position = { c ? 0.4 : -0.4, 0.3, side ? -first * up : first * up };
			mic.sensitivity = side ? -s.second * s.level : s.level;
			mic.max_spl = 400.0;
			ins.add_microphone(mic, std::size_t(c));
		}
	Hammer& stick = ins.add<Hammer>(ins.at(part, { s.where * R, 0.0, 0.0 }), s.mass, s.stiffness, s.exponent, s.speed);
	std::vector<Rattle*> wires;
	if (s.wires > 0.0) {
		// sixteen places along the snare wires, which cross the head in a band 4 cm wide on either side of the middle
		std::uint32_t seed = 7;
		auto random = [&] { seed = seed * 1664525u + 1013904223u; return seed / 4294967296.0; };
		for (int k = 0; k < 16; ++k) {
			const double x = R * (-0.86 + 1.72 * (k + random()) / 16.0), y = 0.04 * random();
			const double mass = 4e-4 * (0.5 + random()), preload = 0.35 * s.wires * (0.5 + random());
			wires.push_back(&ins.add<Rattle>(ins.at(part, { x, y, 1.0 }), mass, preload));
		}
	}
	const double stretch = s.drop * membranes::stretch_per_joule(heads->head(0), MYLAR_E, MYLAR_NU, MYLAR);
	// a bass drum's head is tight from the first touch with what the beater brings, and then only relaxes: letting it
	// stiffen while the beater still holds it down would create energy
	double held = 0.25 * s.mass * s.speed * s.speed;
	const std::size_t n = samples(s.seconds), late = std::size_t(std::llround(std::hypot(0.5, up) / Air().get_c() * RATE));
	const double limp_struck = s.level * acoustics::point_force_pressure(b.struck, 1.0, Air()), limp_other = s.level * acoustics::point_force_pressure(b.other, 1.0, Air());
	Stereo out;
	out.left.resize(n);
	out.right.resize(n);
	std::vector<float> click(n);
	for (std::size_t k = 0; k < n + late; ++k) {
		if (k % 32 == 0 && stretch > 0.0) {
			double E = ins.energy();
			if (s.bass) {
				if (k >= samples(0.012)) held = std::min(held, std::max(E, s.drop_time > 0.0 ? held * std::exp(-32.0 / (s.drop_time * RATE)) : 0.0));
				E = held;
			}
			ins.retune(part, std::sqrt(1.0 + stretch * E));
		}
		ins.step();
		if (k < n) {
			// outward from each head: up from the struck one, down from the other. A close microphone is nearer the beater
			// than the rest of the head
			const double mine = -stick.contact_force() * limp_struck * (s.bass ? 4.0 : 1.0);
			double theirs = 0.0;
			for (const Rattle* q : wires) theirs += q->contact_force() * limp_other;
			click[k] = float(s.bass ? theirs - s.second * mine : mine - s.second * theirs);
		}
		if (k >= late) {  // the sound's way to the microphones
			out.left[k - late] = float(ins.output(0));
			out.right[k - late] = float(ins.output(1));
		}
	}
	signal::highpass(click, RATE, (b.other < 0.2 ? 28.0 : 36.0) / R * std::sqrt(heads->head(0).get_tension() / b.struck));
	for (std::size_t k = 0; k < n; ++k) { out.left[k] += click[k]; out.right[k] += click[k]; }
	damp(out, s.seconds - 0.15, 0.025);
	return out;
}

const double INCH = 0.0254;

Stereo bass_drum(int n, double vel, double, const double* P, const Expression*) {
	// a felt-to-wood beater on a pedal, 0.12 kg at the head; 10 mil heads
	DrumStroke s{ 0.12, 4e4 * std::pow(100.0, P[0]), 1.6, 0.4 + 4.6 * vel, P[1], 2.0, 0.008, P[3], P[4], 0.0, 2.0, 0.05 };
	s.bass = true;
	s.pillow = P[2];
	s.drop_time = P[8] * 1e-3;
	return drum({ 0.5 * P[5] * INCH, P[6] * INCH, 0.35, 0.35, P[7] }, note_hz(n), s);
}

Stereo snare(int n, double vel, double, const double* P, const Expression*) {
	// a drum stick, 22 g of it at the tip; a coated 10 mil head above, a 3 mil one below
	return drum({ 0.5 * P[5] * INCH, P[6] * INCH, 0.36, 0.105, P[7] }, note_hz(n),
	            { 0.022, 2e5 * std::pow(20.0, P[0]), 1.5, 0.4 + 8.0 * vel, P[1], P[2], 0.012, P[3], 1.0, P[4], 1.0, 0.022 });
}

// Toms: the lower the note the bigger the drum, from 16 inches at D#2 to 10 at E3
Stereo tom(int n, double vel, double, const double* P, const Expression*) {
	const double inches = std::clamp(16.0 * std::pow(2.0, -(n - 39) * 0.678 / 13.0), 8.0, 18.0) * P[5];
	return drum({ 0.5 * inches * INCH, P[6] * inches * INCH, 0.35, 0.35, P[7] }, note_hz(n),
	            { 0.024, 2e5 * std::pow(20.0, P[0]), 1.5, 0.4 + 8.0 * vel, P[1], P[2], 0.008, P[3], P[4], 0.0, 2.4, 0.03 });
}

// ======================================================================================================
// Hi-hat: two of the cymbal's shells face to face, the lower one heavier (Instrument::add_contact). The pedal sets the gap
// between them, and where the rims meet they push each other apart: at eight places round half the rim
// (the other half mirrors it) a stiff spring with loss acts whenever they touch, solved implicitly.
// Felts hold each hat at its middle and take energy from it, more so with the foot down.
// Pressed together they stop each other in a tenth of a second or so; barely touching they rattle: the sizzle.
// The keys are what the foot does (the closed, pedal and open ones are General MIDI's 42, 44 and 46):
//   42 closed   43 loose   44 pedal: no stick, the foot claps them shut   45 half open   46 open
// The foot closes a half-open or open hi-hat when the note ends. The Foot switch overrides the keys.
// ======================================================================================================
Stereo hihat(int n, double vel, double hold, const double* P, const Expression*) {
	// the Foot switch holds every stroke closed, or open and left to ring; the pedal's own key stays itself
	const int foot = int(std::lround(P[7]));
	if (foot && n != 44) n = foot == 1 ? 42 : 46;
	const double hard = P[0], where = P[1], eta = P[2], press = P[3], L = P[5] / 22.0;
	const auto design = cymbal_design(int(std::lround(P[4])), P[6] * 1e-3 / L, 0.018 / L);  // the bow, 18 mm, is the hat's own
	const int RIM = 8;
	std::vector<Point> at = { { where * CYMBAL_RADIUS, 0.0, 0.0 } };
	for (int k = 0; k < RIM; ++k) {
		const double th = PI * (k + 0.5) / RIM;
		at.push_back({ 0.985 * CYMBAL_RADIUS * std::cos(th), 0.985 * CYMBAL_RADIUS * std::sin(th), 0.0 });
	}
	at.push_back({ 0.1 * CYMBAL_RADIUS, 0.0, 0.0 });  // the felts that hold each hat at its middle
	const std::size_t FELT = at.size() - 1;
	const auto voices = cymbal_voices(*design, at, 0.01);
	Instrument ins(RATE);
	// the upper hat, then the lower one: a quarter more metal, a little higher in pitch, half hidden behind the upper
	auto add_hat = [&](double higher, double heavier, double level) {
		std::vector<double> w, a, m;
		std::vector<std::vector<double>> shape;
		std::vector<std::array<std::complex<double>, 2>> sound;
		for (const auto& md : voices) {
			if (md.omega * higher / L > 2 * PI * CYMBAL_TOP) break;
			if (md.omega < 2 * PI * 10.0) continue;  // the free shell's rocking: here the clutch holds it
			w.push_back(md.omega * higher / L);
			a.push_back(0.6 + 0.5 * eta * w.back());
			m.push_back(heavier * L * L * L);
			shape.push_back(md.at);
			// free in the air, both faces sound, in opposite phase: what goes round the rim cancels the bass
			const double g = level * L * higher * (1.0 - acoustics::bend_round(L * CYMBAL_RADIUS, w.back(), Air()));
			const auto way = std::polar(1.0, -w.back() / Air().get_c());  // 1 m to the microphones
			sound.push_back({ md.sound[0] * g * way, md.sound[1] * g * way });
		}
		const auto part = ins.add_part(ModalModel(w, a, m, [shape](std::size_t i, const Point& p) { return shape[i][std::size_t(std::lround(p.x))]; }));
		ins.set_radiator(part, two_places(sound, { -0.4, 0.3, 0.866 }, { 0.4, 0.3, 0.866 }));
		return part;
	};
	const auto up = add_hat(1.0, 1.0, 0.4), low = add_hat(1.12, 1.25, 0.2);
	for (int c = 0; c < 2; ++c) {
		acoustics::Microphone mic;
		mic.position = { c ? 0.4 : -0.4, 0.3, 0.866 };
		mic.sensitivity = 1.0;
		mic.self_noise_dba = -60.0;
		mic.hears_pushes = true;
		ins.add_microphone(mic, std::size_t(c));
	}
	auto place = [](std::size_t k) { return Point{ double(k), 0.0, 0.0 }; };
	// the gap: negative = pressed together. The foot brings the hats together at u, then leans on them
	const double K = 8e4, squeeze = -press / (RIM * K), u = n == 44 ? 0.1 + 0.6 * vel : 0.06;
	const double start = n == 42 ? squeeze : n == 43 ? 0.0 : n == 44 ? 1.5e-3 : n == 45 ? 1.2e-4 : 4e-3;
	const double leaves = n == 44 ? 0.0 : n >= 45 ? (foot == 2 ? 3.2 : std::min(hold, 5.0)) : 1e9;
	const double shut = leaves + start / u;
	auto gap = [&](double t) { return t < leaves ? start : t < shut ? start - u * (t - leaves) : std::max(squeeze, -u * (t - shut)); };
	const double contact = 1.5e-3 * std::pow(0.068, hard) * (1.3 - 0.5 * vel);
	if (n != 44) ins.add<Mallet>(ins.at(up, place(0)), 0.0, -(0.004 + 0.05 * vel * vel), contact);
	Damper& felt_up = ins.add<Damper>(ins.at(up, place(FELT)), 1.0), &felt_low = ins.add<Damper>(ins.at(low, place(FELT)), 1.0);
	std::vector<std::size_t> rim;
	for (std::size_t k = 1; k < FELT; ++k) rim.push_back(ins.add_contact(ins.at(up, place(k)), ins.at(low, place(k)), K, 25.0, start));
	const double seconds = n == 42 ? 1.0 : n == 43 ? 2.0 : n == 44 ? 0.8 : leaves + 0.8;
	const std::size_t total = samples(seconds), late = std::size_t(std::llround(RATE / Air().get_c()));  // 1 m
	Stereo out;
	out.left.resize(total);
	out.right.resize(total);
	for (std::size_t s = 0; s < total + late; ++s) {
		const double g = gap(double(s + 1) / RATE), felt = 1.0 + 60.0 * std::clamp(-g / 1e-4, 0.0, 1.5);  // [N s/m]: gripped harder with the foot down
		for (const auto c : rim) ins.set_gap(c, g);
		felt_up.set_resistance(felt);
		felt_low.set_resistance(felt);
		ins.step();
		if (s >= late) {
			out.left[s - late] = float(ins.output(0));
			out.right[s - late] = float(ins.output(1));
		}
	}
	signal::highpass(out.left, RATE, 2 * PI * 180.0);  // the foot's slow push is not sound
	signal::highpass(out.right, RATE, 2 * PI * 180.0);
	damp(out, seconds - 0.2, 0.03);
	return out;
}

// ======================================================================================================
// Clarinet: a cylindrical bore (7.5 mm radius) whose length is solved per note, a single reed, and a
// microphone 1 m from the open end. The player's breath rises in 25 ms and falls in 30 ms.
// Construction: the bore radius and the reed's strength (the pressure that closes it). Both move the
// played pitch, so the bore length is re-solved and recalibrated by playing, as for the standard build.
// ======================================================================================================
struct Clarinet { double radius = 0.0075, closing = 6000.0; };
Clarinet clarinet_build(const double* P) { return { P[3] * 1e-3, 6000.0 * P[4] }; }

// Bore length whose first impedance peak is at frequency f
double bore_length(double f, double radius) {
	const double target = 2 * PI * f;
	return brent([target, radius](double L) {
		const auto m = pipes::input_modal_model(pipes::Pipe(L, radius), 1.5 * target + 2 * PI * 400.0);
		return (m.count() ? m.omega(0) : 1e9) - target;
	}, 0.03, 1.5, 1e-9, std::size_t(200));
}

std::vector<float> clarinet_play(double length, const Clarinet& c, double vel, double hold, const double* P, bool mic_only,
                                 const Expression* expr = nullptr);

// Frequency actually played: zero crossings of the mouthpiece pressure between 0.2 and 0.5 s
double played_frequency(double length, const Clarinet& c, const double* P) {
	const auto y = clarinet_play(length, c, 0.8, 0.6, P, false);
	return signal::crossing_omega(y, RATE, samples(0.2), samples(0.5)) / (2 * PI);
}

// The reed plays a little above the bore's resonance (more for low notes and strong breath). Like a
// player, the instrument is tuned: two secant steps on the bore length, per note, reed and bore.
double clarinet_length(int n, const Clarinet& c, const double* P) {
	static Cache<std::tuple<int, long, long, long, long>, double> cache(2000);
	const auto key = std::make_tuple(n, std::lround(P[0] * 100), std::lround(P[1] * 20), std::lround(c.radius * 1e6), std::lround(c.closing));
	if (const auto hit = cache.find(key)) return *hit;
	const double f = note_hz(n);
	double L0 = bore_length(f, c.radius), f0 = played_frequency(L0, c, P);
	double L = L0;
	if (f0 > 0.0) {
		double L1 = L0 * f0 / f, f1 = played_frequency(L1, c, P);
		L = L1;
		if (f1 > 0.0 && std::abs(f1 - f0) > 1e-9) L = L1 + (f - f1) * (L1 - L0) / (f1 - f0);
	}
	cache.store(key, L);
	return L;
}

std::vector<float> clarinet_play(double length, const Clarinet& c, double vel, double hold, const double* P, bool mic,
                                 const Expression* expr) {
	const double zeta = P[0], breath = P[1], blend = P[2];
	const pipes::Pipe bore(length, c.radius);
	const ModalModel model = pipes::input_modal_model(bore, 2 * PI * 7000.0);
	const double PM = c.closing, Z0 = bore.characteristic_impedance();
	const double A = Reed::open_area(zeta, Z0, PM);
	const double x = Reed::threshold(zeta, Z0, std::abs(bore.input_impedance(model.omega(0))));  // where it starts to sound
	auto blowing = [&](double v) { return std::min(0.95, x * (1.06 + (0.12 + 0.5 * v) * breath)) * PM; };
	const double pm = blowing(vel);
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
		if (expr) {
			// the pitch line moves the bore's effective length (every 32 samples); the dynamics line is breath
			if (k % 32 == 0) ins.retune(p, std::pow(2.0, expr->pitch_at(t) / 1200.0));
			reed.set_pressure(blowing(expr->dynamics_at(t, vel)) * env);
		} else reed.set_pressure(pm * env);
		ins.step();
		mono[k] = float(ins.output(0));
	}
	return mono;
}

Stereo clarinet(int n, double vel, double hold, const double* P, const Expression* expr) {
	const Clarinet c = clarinet_build(P);
	const auto mono = clarinet_play(clarinet_length(n, c, P), c, vel, hold, P, true, expr);
	Stereo out;
	pan(mono, n, 0.3, out);
	scale(out, 8.0);
	return out;
}

// ======================================================================================================
// The violin family: four strings, fingered, bowed (friction curve with stick and slip). The string pushes
// on the bridge; a body made of resonances turns that force into sound. The violin's body is read from
// published bridge mobilities (B1-, B1+ "signature" modes near 470/540 Hz, the bridge hill near 2.5 kHz);
// the viola's and cello's are the same pattern moved down by their body size (cello A0 near 105 Hz).
// Construction: string tension and length (the string's mass is chosen for the pitch, as a string maker
// does) and the body's size, which moves every body resonance by 1 / size.
// Expression: the pitch line slides the stopping finger (Instrument::retune every 32 samples); the
// dynamics line sets bow speed and force together.
// ======================================================================================================
struct BowedString { int open; double tension, radius; };
struct BowedFamily {
	BowedString strings[4];
	double length;     // standard open string length [m]
	double body;       // body size relative to the violin
	double level;      // output scale
	double force;      // standard bow force relative to the violin's (heavy strings need more to speak cleanly)
};
const BowedFamily VIOLIN{ { { 55, 44.0, 0.40e-3 }, { 62, 41.0, 0.35e-3 }, { 69, 55.0, 0.30e-3 }, { 76, 77.0, 0.13e-3 } }, 0.328, 1.0, 4.0, 1.0 };
const BowedFamily VIOLA{ { { 48, 51.0, 0.60e-3 }, { 55, 46.0, 0.50e-3 }, { 62, 47.0, 0.40e-3 }, { 69, 60.0, 0.32e-3 } }, 0.380, 1.17, 3.1, 1.0 };
const BowedFamily CELLO{ { { 36, 130.0, 0.90e-3 }, { 43, 120.0, 0.70e-3 }, { 50, 130.0, 0.55e-3 }, { 57, 150.0, 0.42e-3 } }, 0.690, 2.6, 0.9, 2.0 };

int bowed_string_for(const BowedFamily& f, int n) {
	for (int s = 3; s >= 0; --s)
		if (n >= f.strings[s].open && (n - f.strings[s].open <= 6 || (s == 3 && n - f.strings[s].open <= 17))) return s;
	return 0;
}

ModalModel bowed_string(const BowedFamily& f, int n, int s, double tension, double length, double& L, double& T, double& Z0) {
	const auto& v = f.strings[s];
	L = length * std::pow(2.0, -double(std::max(0, n - v.open)) / 12.0);
	T = v.tension * tension;
	const double mu = strings::mass_for_pitch(length, T, 2 * PI * note_hz(v.open));
	Z0 = std::sqrt(T * mu);
	const strings::String str(L, mu, T, v.radius, { 2e11, 4e7 });
	return strings::modal_model(str, Air(), 2 * PI * 12000.0);
}

ModalModel bowed_body(double size) {
	struct R { double hz, Q, mass; };
	const R res[] = { { 275, 12, 0.40 }, { 405, 20, 0.25 }, { 470, 25, 0.06 }, { 540, 25, 0.08 }, { 700, 18, 0.15 },
	                  { 980, 15, 0.12 }, { 1300, 12, 0.10 }, { 1700, 10, 0.10 }, { 2500, 3, 0.012 }, { 3300, 4, 0.03 }, { 4500, 5, 0.06 } };
	std::vector<double> w, a, m;
	for (const auto& r : res) { w.push_back(2 * PI * r.hz / size); a.push_back(PI * r.hz / size / r.Q); m.push_back(r.mass * size * size); }
	return ModalModel(w, a, m, [](std::size_t, const Point&) { return 1.0; });
}

// One bowed note. scale0: the player's intonation (a frequency factor applied from the start)
Stereo bowed_play(const BowedFamily& f, int n, double vel, double hold, const double* P, const Expression* expr, double scale0) {
	const double beta = P[0], pressure = P[1], blend = P[2];
	const int s = bowed_string_for(f, n);
	double L, T, Z0;
	const ModalModel model = bowed_string(f, n, s, P[3], P[4], L, T, Z0);
	Instrument ins(RATE);
	const auto p = ins.add_part(model);
	ins.retune(p, scale0);
	auto& bow = ins.add<Bow>(ins.at(p, { beta * L }), 0.0, 0.0, 0.8, 0.3, 0.1, 0.0, hold + 0.05);
	const double dx = 0.002;
	ins.add_pickup(ins.at(p, { dx }), Measure::Displacement, T / dx);  // force on the bridge [N]
	ModalBank body(bowed_body(f.body * P[5]), 1.0 / RATE);
	const std::size_t bp = body.add_point({});
	const double Z0A = VIOLIN.strings[2].tension / (2.0 * VIOLIN.length * 440.0);  // sqrt(T mu) of the violin's open A
	auto speed = [](double v) { return 0.05 + 0.30 * v; };  // bow speed [m/s] for dynamics 0..1
	auto force = [&](double v) { return 0.08 * f.force * (speed(v) / 0.15) * std::pow(0.1 / beta, 1.5) * (Z0 / Z0A) * pressure; };
	const double length = hold + 1.2;
	std::vector<float> mono(samples(length));
	double vprev = 0.0;
	for (std::size_t k = 0; k < mono.size(); ++k) {
		const double t = double(k) / RATE;
		double env = std::min(1.0, t / 0.08);
		if (t > hold) env *= std::max(0.0, 1.0 - (t - hold) / 0.04);
		const double v = expr ? expr->dynamics_at(t, vel) : vel;
		if (expr && k % 32 == 0) ins.retune(p, scale0 * std::pow(2.0, expr->pitch_at(t) / 1200.0));
		bow.set_speed(speed(v) * env);
		bow.set_force(force(v) * env);
		ins.step();
		const double F = ins.output(0);
		body.apply_force(bp, F);
		body.step();
		const double vb = body.velocity(bp);
		const double radiated = (vb - vprev) * RATE;  // a small body radiates like its acceleration
		vprev = vb;
		mono[k] = float(blend * radiated * 1e-3 * f.body * f.body + (1.0 - blend) * F * 0.05);
	}
	Stereo out;
	pan(mono, n, 0.3, out);
	scale(out, f.level);
	return out;
}

// A bowed string sounds a little flat of its free pitch, more on low strings and with a firm bow; a
// player hears it and places the finger (or tunes the open string) to correct it. Here: the note is
// bowed once at the standard bowing, its pitch measured and corrected, twice (the result is kept).
double bowed_intonation(const BowedFamily& f, int n, const double* P) {
	static Cache<std::tuple<const BowedFamily*, int, long, long, long>, double> cache(2000);
	const auto key = std::make_tuple(&f, n, std::lround(P[3] * 1e4), std::lround(P[4] * 1e5), std::lround(P[5] * 1e4));
	if (const auto hit = cache.find(key)) return *hit;
	const double play[MAX_PARAMS] = { 0.1, 1.0, 0.8, P[3], P[4], P[5], 0.0, 0.0 };
	const double f0 = note_hz(n);
	double scale = 1.0;
	for (int step = 0; step < 2; ++step) {
		const double fm = peak_hz(bowed_play(f, n, 0.75, 2.0, play, nullptr, scale).left, f0, 0.4, 1.5);
		if (!(fm > 0.0) || std::abs(1200.0 * std::log2(fm / f0)) < 0.2) break;
		scale *= f0 / fm;
	}
	cache.store(key, scale);
	return scale;
}

Stereo bowed(const BowedFamily& f, int n, double vel, double hold, const double* P, const Expression* expr) {
	return bowed_play(f, n, vel, hold, P, expr, bowed_intonation(f, n, P));
}

Stereo violin(int n, double vel, double hold, const double* P, const Expression* e) { return bowed(VIOLIN, n, vel, hold, P, e); }
Stereo viola(int n, double vel, double hold, const double* P, const Expression* e) { return bowed(VIOLA, n, vel, hold, P, e); }
Stereo cello(int n, double vel, double hold, const double* P, const Expression* e) { return bowed(CELLO, n, vel, hold, P, e); }

using RenderFn = Stereo (*)(int, double, double, const double*, const Expression*);
// uses: the audPhysLib parts the design runs on, one per line, "header|name|what it does here" (shown in the page)
struct Entry { InstrumentInfo info; RenderFn render; const char* uses; };

const std::vector<Entry>& entries() {
	// playing controls first (indices 0-2, as saved songs expect), then construction
	static const std::vector<Entry> e = {
		{ { "piano", "Grand Piano", "Keys", 33, 96, false, 0.6, false,
		    { { "Hammer hardness", "x", 0.3, 3.0, 1.0 }, { "Strike point", "of length", 0.06, 0.2, 0.125 }, { "Unison detune", "cents", 0.0, 3.0, 0.6 },
		      { "String length", "x", 0.6, 1.4, 1.0, true }, { "String tension", "x", 0.75, 1.3, 1.0, true },
		      { "Strings per note", "", 0, 2, 2, true, "1|2|3 (2 in the bass)" }, { "Hammer weight", "x", 0.6, 1.6, 1.0, true } },
		    "Stiff steel strings (wound in the bass), three per note above A#2, tuned by tension and length scaling from Chaigne & Askenfelt's C4; "
		    "felt hammers with their nonlinear force law; the bridge force is the output. Inharmonicity, hammer brightness with velocity and unison "
		    "beating come from the physics. Shorter strings (an upright, 0.7x) are more inharmonic; the wire's weight is re-chosen so every note "
		    "stays at pitch." }, piano,
		    "strings|strings::stiff_modal_model|stiff steel strings, two or three per note\n"
		    "strings|strings::solid_wire_mass_for_pitch|the wire that sounds the note, its stiffness allowed for\n"
		    "instrument|Hammer|the felt hammer's nonlinear contact\n"
		    "instrument|Instrument::add_pickup|the force on the bridge" },
		{ { "guitar", "Classical Guitar", "Strings", 40, 83, false, 2.5, false,
		    { { "Pluck point", "of length", 0.05, 0.3, 0.15 }, { "String direct", "mix", 0.0, 1.0, 0.35 }, { "String damping", "x", 0.5, 2.5, 1.0 },
		      { "String tension", "x", 0.8, 1.25, 1.0, true }, { "Scale length", "m", 0.6, 0.68, 0.65, true },
		      { "Top wood", "", 0, 1, 0, true, "Spruce|Cedar" }, { "Top thickness", "x", 0.8, 1.25, 1.0, true } },
		    "Nylon strings, each joined at the saddle to a braced top computed by finite elements (clamped edge, sound hole, fan bracing). Two "
		    "microphones 0.5 m away hear the top's 86 modes; the string's own motion can be mixed in. Every note's tension is solved against the "
		    "top's pull, so a thinner or cedar top (lower modes, more give) stays in tune." }, guitar,
		    "strings|strings::modal_model|nylon strings\n"
		    "strings|strings::frequency_on_support|how far the top pulls each string off its pitch\n"
		    "fem|fem::Plate|the braced top: 86 modes by finite elements (computed beforehand)\n"
		    "instrument|Instrument::connect|string joined to top at the saddle\n"
		    "modal|set_static_compliance|the give of the modes left out\n"
		    "acoustics|Microphone|each mode heard at a place, with its travel time" },
		{ { "marimba", "Marimba", "Mallets", 45, 96, false, 2.5, false,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.45 }, { "Strike point", "of length", 0.2, 0.5, 0.38 }, { "Wood loss", "eta", 0.003, 0.02, 0.008 },
		      { "Bar wood", "", 0, 1, 0, true, "Rosewood|Padauk" }, { "Bar width", "x", 0.75, 1.3, 1.0, true } },
		    "Bars with a parabolic undercut; every bar's length and arch depth were solved with a finite-element Timoshenko beam so the first "
		    "overtone is exactly two octaves up (the top four bars cannot reach it and keep the deepest arch). Hung on cords at the nodes. Padauk "
		    "bars are the rosewood bars scaled to padauk's lower stiffness-to-weight: same pitch and overtone, about 9% smaller." }, marimba,
		    "fem|fem::Beam|the undercut bar, a finite-element Timoshenko beam on its cords\n"
		    "tools|brent|length and arch solved for the note and a 4 : 1 overtone (beforehand)\n"
		    "instrument|Mallet|the stroke" },
		{ { "glock", "Glockenspiel", "Mallets", 79, 108, false, 4.0, false,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.7 }, { "Strike point", "of length", 0.3, 0.5, 0.45 }, { "Bar loss", "eta", 5e-5, 1e-3, 2e-4 },
		      { "Bar metal", "", 0, 2, 0, true, "Steel|Aluminium|Brass" }, { "Bar thickness", "mm", 5.0, 10.0, 8.0, true }, { "Bar width", "mm", 24.0, 40.0, 32.0, true } },
		    "Metal bars free at both ends; exact Timoshenko modes, length solved per note for any metal and cross-section. Overtones at about 2.7x and "
		    "5.2x: the bright, bell-like inharmonic spectrum of the real instrument." }, glockenspiel,
		    "bars|bars::BarModes|exact Timoshenko modes of a free bar\n"
		    "tools|brent|the length that sounds the note\n"
		    "instrument|Mallet|the stroke" },
		{ { "timpani", "Timpani", "Drums", 38, 57, false, 4.0, false,
		    { { "Mallet hardness", "", 0.0, 1.0, 0.4 }, { "Strike radius", "of radius", 0.5, 0.92, 0.75 }, { "Head loss", "eta", 2e-4, 4e-3, 1e-3 },
		      { "Drum size", "x", 0.85, 1.15, 1.0, true }, { "Kettle volume", "x", 0.6, 1.6, 1.0, true }, { "Head weight", "x", 0.7, 1.5, 1.0, true } },
		    "Mylar heads loaded by the air on both faces and by the kettle's air spring; tension solved so the (1,1) mode is the note. Air loading pulls "
		    "the overtones toward 1 : 1.5 : 2 : 2.5, which gives the drum its pitch. Two overhead microphones. A changed drum is designed in your "
		    "browser: a few seconds per note the first time." }, timpani,
		    "membranes|membranes::air_loaded_modes|a head carrying air, over a kettle's air spring\n"
		    "tools|brent|the tension that sounds the note\n"
		    "acoustics|acoustics::BaffledCircle|the head's sound (Rayleigh integral)\n"
		    "instrument|Mallet|the stroke\n"
		    "acoustics|Microphone|each mode heard at a place, with its travel time" },
		{ { "clarinet", "Clarinet", "Winds", 50, 84, true, 0.35, true,
		    { { "Reed opening", "zeta", 0.25, 0.5, 0.35 }, { "Breath", "x", 0.2, 1.6, 1.0 }, { "Mouthpiece mix", "", 0.0, 1.0, 0.2 },
		      { "Bore radius", "mm", 6.5, 8.5, 7.5, true }, { "Reed strength", "x", 0.7, 1.4, 1.0, true } },
		    "A single reed (quasi-static valve) on a cylindrical bore whose length is solved per note, then corrected by playing it; the impedance "
		    "peaks of the bore are its modes. Odd harmonics dominate inside; the open end radiates to a microphone 1 m away. Sounds only above the "
		    "blowing threshold; a stronger reed needs more breath." }, clarinet,
		    "pipes|pipes::input_modal_model|the bore's impedance peaks as modes\n"
		    "instrument|Reed::threshold|the breath at which it starts to sound\n"
		    "instrument|Reed|the reed as a pressure-controlled valve\n"
		    "pipes|pipes::end_radiator|sound from the open end\n"
		    "instrument|Instrument::retune|the pitch line\n"
		    "acoustics|Microphone|each mode heard at a place, with its travel time" },
		{ { "violin", "Violin", "Strings", 55, 93, true, 1.2, true,
		    { { "Bow position", "of length", 0.05, 0.2, 0.1 }, { "Bow force", "x", 0.4, 2.0, 1.0 }, { "Body", "mix", 0.0, 1.0, 0.8 },
		      { "String tension", "x", 0.8, 1.2, 1.0, true }, { "String length", "m", 0.31, 0.36, 0.328, true }, { "Body size", "x", 0.85, 1.25, 1.0, true } },
		    "Four strings, fingered, driven by a bow with stick-slip friction (Helmholtz motion); the force on the bridge drives a body built from the "
		    "resonances of published bridge mobility measurements, heard as radiated sound. A larger body moves every resonance down." }, violin,
		    "strings|strings::modal_model|the string: its modes, stiffness and losses\n"
		    "instrument|Bow|stick-slip friction, solved at every sample\n"
		    "instrument|Instrument::retune|slides and vibrato as a changing string length\n"
		    "modal|ModalBank|the body: measured resonances driven by the bridge" },
		{ { "viola", "Viola", "Strings", 48, 86, true, 1.2, true,
		    { { "Bow position", "of length", 0.05, 0.2, 0.1 }, { "Bow force", "x", 0.4, 2.0, 1.0 }, { "Body", "mix", 0.0, 1.0, 0.8 },
		      { "String tension", "x", 0.8, 1.2, 1.0, true }, { "String length", "m", 0.36, 0.41, 0.38, true }, { "Body size", "x", 0.85, 1.25, 1.0, true } },
		    "The violin's physics a fifth lower: strings C3 G3 D4 A4 on a 380 mm length, a body 17% larger." }, viola,
		    "strings|strings::modal_model|the string: its modes, stiffness and losses\n"
		    "instrument|Bow|stick-slip friction, solved at every sample\n"
		    "instrument|Instrument::retune|slides and vibrato as a changing string length\n"
		    "modal|ModalBank|the body: measured resonances driven by the bridge" },
		{ { "cello", "Cello", "Strings", 36, 74, true, 1.2, true,
		    { { "Bow position", "of length", 0.05, 0.2, 0.1 }, { "Bow force", "x", 0.4, 2.0, 1.0 }, { "Body", "mix", 0.0, 1.0, 0.8 },
		      { "String tension", "x", 0.8, 1.2, 1.0, true }, { "String length", "m", 0.65, 0.72, 0.69, true }, { "Body size", "x", 0.85, 1.25, 1.0, true } },
		    "Strings C2 G2 D3 A3 on a 690 mm length, bowed; the body's resonances sit 2.6 times lower than the violin's." }, cello,
		    "strings|strings::modal_model|the string: its modes, stiffness and losses\n"
		    "instrument|Bow|stick-slip friction, solved at every sample\n"
		    "instrument|Instrument::retune|slides and vibrato as a changing string length\n"
		    "modal|ModalBank|the body: measured resonances driven by the bridge" },
		// last, so that the others keep their places
		{ { "cymbal", "Cymbal", "Drums", CYMBAL_LOWEST, CYMBAL_HIGHEST, false, 6.0, false,
		    { { "Stick hardness", "", 0.0, 1.0, 0.75 }, { "Strike radius", "of radius", 0.08, 0.97, 0.65 }, { "Metal loss", "eta", 3e-5, 3e-3, 1e-4 },
		      { "Alloy", "", 0, 2, 0, true, "Bell bronze|Soft bronze|Brass" }, { "Edge thickness", "mm", 0.7, 2.0, 1.2, true },
		      { "Bow height", "mm", 8.0, 45.0, 24.0, true },
		      { "Hammering", "unevenness", 0.0, 0.03, 0.01, true } },
		    "A thin bronze shell with a shallow bow and a raised bell, free all round: several hundred modes from finite elements along its profile. The "
		    "key chooses the size, not a pitch: 22 inches at the lowest key down to 8 at the highest (thickness and bow are given for 22 inches and shrink with it). Strike near the middle for the bell's clear ping, "
		    "halfway out for a ride, near the edge for its low hum. Hammering mixes neighbouring modes; at 0 the shell is flawless, and more of a gong. Two microphones. The model is linear: strokes ring and shimmer, but the swelling "
		    "crash of a very hard one is not modelled.", false }, cymbal,
		    "fem|fem::round_modes|several hundred modes of a thin bronze shell\n"
		    "modal|uneven_turns|hammering: neighbouring modes mixed\n"
		    "fem|fem::far_field|the shell's sound\n"
		    "instrument|Mallet|the stick\n"
		    "acoustics|Microphone|each mode heard at a place, with its travel time" },
		{ { "kick", "Bass Drum", "Drums", 28, 43, false, 2.0, false,
		    { { "Beater hardness", "", 0.0, 1.0, 0.8 }, { "Strike radius", "of radius", 0.0, 0.6, 0.1 }, { "Muffling", "1/s", 0.0, 150.0, 14.0 },
		      { "Batter mic", "mix", 0.0, 1.0, 1.0 }, { "Pitch drop", "x", 0.0, 6.0, 2.0 },
		      { "Diameter", "in", 18.0, 26.0, 24.0, true }, { "Depth", "in", 12.0, 20.0, 18.0, true }, { "Front head tension", "x", 0.5, 2.0, 1.0, true },
		      { "Drop time", "ms", 0.0, 100.0, 0.0 } },
		    "Two 10 mil heads joined by the air shut in the shell, struck by a pedal beater that bounces off by itself. The key is the tuning: the tension is "
		    "solved so the lowest mode, both heads moving together, is the note. A hard stroke stretches the head, so it starts sharp and falls. One "
		    "microphone is close to the front head; a second one on the beater's side adds the click. Muffling is a pillow against the heads near the rim: "
		    "it takes the overtones and leaves the thud. A drop time above 0 slows the fall of the pitch beyond what a real head does, for the sound of records." }, bass_drum,
		    "membranes|membranes::tuned_heads|two heads joined by the air in the shell, tuned to the note\n"
		    "instrument|Hammer|the beater, which bounces off by itself\n"
		    "membranes|TwoHeads::ring_motion|the pillow, by each mode's motion near the rim\n"
		    "membranes|membranes::stretch_per_joule|the pitch drop of a stretched head\n"
		    "membranes|membranes::HeadsRadiator|how both heads sound, front and back\n"
		    "acoustics|acoustics::point_force_pressure|the click" },
		{ { "snare", "Snare Drum", "Drums", 48, 62, false, 1.2, false,
		    { { "Stick hardness", "", 0.0, 1.0, 0.6 }, { "Strike radius", "of radius", 0.0, 0.85, 0.2 }, { "Muffling", "1/s", 0.0, 60.0, 14.0 },
		      { "Bottom mic", "mix", 0.0, 1.0, 0.5 }, { "Wire tension", "x", 0.0, 3.0, 1.0 },
		      { "Diameter", "in", 12.0, 15.0, 14.0, true }, { "Depth", "in", 3.5, 8.0, 5.5, true }, { "Bottom head tension", "x", 0.5, 2.0, 0.9, true } },
		    "A 10 mil head above, a 3 mil one below, joined by the air between them. The snare wires are sixteen small masses held against the bottom head: "
		    "when it moves they lose contact and slap back, which makes the rattle; looser wires rattle longer, and at 0 they are thrown off. The key is "
		    "the tuning with the wires off; their weight lowers it by about a semitone. A second microphone listens underneath.", false }, snare,
		    "membranes|membranes::tuned_heads|two heads joined by the air in the shell\n"
		    "instrument|Rattle|sixteen loose places along the snare wires\n"
		    "instrument|Hammer|the stick\n"
		    "membranes|membranes::HeadsRadiator|how both heads sound, above and below\n"
		    "acoustics|acoustics::point_force_pressure|the crack and the hiss" },
		{ { "tom", "Toms", "Drums", 36, 55, false, 2.4, false,
		    { { "Stick hardness", "", 0.0, 1.0, 0.4 }, { "Strike radius", "of radius", 0.0, 0.85, 0.3 }, { "Muffling", "1/s", 0.0, 40.0, 3.0 },
		      { "Bottom mic", "mix", 0.0, 1.0, 0.0 }, { "Pitch drop", "x", 0.0, 2.0, 1.0 },
		      { "Drum size", "x", 0.8, 1.25, 1.0, true }, { "Depth", "of diameter", 0.5, 1.1, 0.75, true }, { "Bottom head tension", "x", 0.5, 2.0, 1.0, true } },
		    "Two heads joined by the air in the shell. The key is the tuning, and lower keys are bigger drums: a 16 inch floor tom at D#2, a 10 inch rack tom at "
		    "E3. The tension is solved so the lowest mode is the note; a hard stroke stretches the head, starts sharp and falls to it." }, tom,
		    "membranes|membranes::tuned_heads|two heads joined by the air in the shell\n"
		    "instrument|Hammer|the stick\n"
		    "membranes|membranes::stretch_per_joule|the pitch drop of a stretched head\n"
		    "membranes|membranes::HeadsRadiator|how the heads sound" },
		{ { "hihat", "Hi-hat", "Drums", 42, 46, false, 0.8, false,
		    { { "Stick hardness", "", 0.0, 1.0, 0.75 }, { "Strike radius", "of radius", 0.1, 0.97, 0.85 }, { "Metal loss", "eta", 3e-5, 3e-3, 4e-4 },
		      { "Foot pressure", "N", 5.0, 200.0, 60.0 },
		      { "Alloy", "", 0, 2, 0, true, "Bell bronze|Soft bronze|Brass" }, { "Diameter", "in", 12.0, 16.0, 14.0, true }, { "Edge thickness", "mm", 0.7, 1.5, 1.0, true },
		      { "Foot", "", 0, 2, 0, false, "By key|Closed|Open" } },
		    "Two thin bronze shells, rim to rim, that push on each other wherever they touch. The key is what the foot does: F#2 closed, G2 loose, G#2 the "
		    "pedal alone, A2 half open, A#2 open. Pressed together they stop each other quickly; barely touching they sizzle. The foot closes an "
		    "open hi-hat when the note ends. The Foot switch holds the whole track closed, or open and ringing, whatever the key.", false }, hihat,
		    "fem|fem::round_modes|two thin bronze shells\n"
		    "instrument|Instrument::add_contact|their rims pushing on each other where they touch\n"
		    "instrument|Instrument::set_gap|the pedal\n"
		    "instrument|Damper|the felts that hold them\n"
		    "acoustics|Microphone|each mode heard at a place, with its travel time" },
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
		for (const auto& e : entries()) { v.push_back(e.info); v.back().uses = e.uses; }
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
		  << ",\"highest\":" << i.highest << ",\"sustained\":" << (i.sustained ? "true" : "false") << ",\"expressive\":" << (i.expressive ? "true" : "false") << ",\"tail\":" << i.tail
		  << ",\"about\":\"" << escape(i.about) << "\",\"params\":[";
		for (std::size_t k = 0; k < i.params.size(); ++k) {
			const auto& p = i.params[k];
			o << (k ? "," : "") << "{\"name\":\"" << escape(p.name) << "\",\"unit\":\"" << escape(p.unit) << "\",\"lo\":" << p.lo << ",\"hi\":" << p.hi
			  << ",\"def\":" << p.def << ",\"build\":" << (p.build ? "true" : "false");
			if (p.choices) o << ",\"choices\":\"" << escape(p.choices) << "\"";
			o << "}";
		}
		o << "],\"uses\":[";
		std::istringstream lines(i.uses);
		std::string line;
		for (bool more = false; std::getline(lines, line); more = true) {
			const auto a = line.find('|'), b = line.find('|', a + 1);
			o << (more ? "," : "") << "[\"" << escape(line.substr(0, a).c_str()) << "\",\"" << escape(line.substr(a + 1, b - a - 1).c_str()) << "\",\"" << escape(line.substr(b + 1).c_str()) << "\"]";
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
		v.push_back({ dipole().normalized(), 0.0, "Bare metal bars: a dipole, loud above and below, silent edge-on." });
		v.push_back({ piston(0.36).normalized(), 90 * deg, "The head faces the ceiling (a 36 cm disc): the higher the partial, the more it goes up rather than sideways." });
		v.push_back({ piston(0.0075).normalized(), -40 * deg, "The open end of the bore (7.5 mm radius) points down and forward: nearly omni at every pitch, as this bore has no bell." });
		v.push_back({ piston(0.09, {}, 3.0).normalized(), 50 * deg, "The top plate faces up and forward under the chin (a 9 cm board): omni low down, upward and forward above about 2 kHz." });
		v.push_back({ piston(0.105, {}, 3.0).normalized(), 45 * deg, "The top plate faces up and forward (a 10.5 cm board): omni low down, upward and forward above about 1.6 kHz." });
		v.push_back({ piston(0.22, {}, 3.0).normalized(), 10 * deg, "The top plate faces the audience (a 22 cm board): omni in the bass, forward above about 800 Hz." });
		v.push_back({ dipole().normalized(), -25 * deg, "A thin plate with both faces open, its top tilted 25 degrees toward the listener: a dipole, loud above and below, quiet edge-on." });
		v.push_back({ piston(0.28).normalized(), 0.0, "The front head faces the audience (a 28 cm disc): omni in the bass, the beater's click mostly forward." });
		v.push_back({ piston(0.178).normalized(), 75 * deg, "The top head (an 18 cm disc), tilted a little forward: omni low down, the crack goes mostly upward." });
		v.push_back({ piston(0.16).normalized(), 65 * deg, "The top head (a 16 cm disc), tilted toward the player: omni low down, the attack goes mostly upward." });
		v.push_back({ dipole().normalized(), 0.0, "Two thin plates lying flat, both faces open: a dipole, loud above and below, quiet edge-on." });
		return v;
	}();
	return r.at(std::size_t(instrument));
}

double line_at(const std::vector<std::pair<double, double>>& pts, double t) {
	if (pts.empty()) return 0.0;
	if (t <= pts.front().first) return pts.front().second;
	// the first point at or after t (called every sample: a search by halves, so long lines cost little)
	const auto b = std::lower_bound(pts.begin(), pts.end(), t, [](const auto& p, double x) { return p.first < x; });
	if (b == pts.end()) return pts.back().second;
	const auto a = b - 1;
	return a->second + (b->second - a->second) * (t - a->first) / (b->first - a->first);
}
double Expression::pitch_at(double t) const { return line_at(pitch, t); }
double Expression::dynamics_at(double t, double velocity) const { return dynamics.empty() ? velocity : clamp01(line_at(dynamics, t)); }

Stereo render(int instrument, int note, double velocity, double hold, const double* params, const Expression* expression) {
	const auto& e = entries().at(std::size_t(instrument));
	note = std::clamp(note, e.info.lowest, e.info.highest);
	double p[MAX_PARAMS];
	for (std::size_t k = 0; k < MAX_PARAMS; ++k)
		if (k < e.info.params.size()) {
			const Param& q = e.info.params[k];
			p[k] = std::clamp(params ? params[k] : q.def, q.lo, q.hi);
			if (q.choices) p[k] = std::round(p[k]);
		} else p[k] = 0.0;
	const bool follow = expression && e.info.expressive && (!expression->pitch.empty() || !expression->dynamics.empty());
	return e.render(note, clamp01(velocity), std::max(hold, 0.02), p, follow ? expression : nullptr);
}

} // namespace daw
