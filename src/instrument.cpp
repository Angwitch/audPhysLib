#include "audphys/instrument.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include "audphys/tools.hpp"

namespace audphys {

// ---- Mallet ----------------------------------------------------------------------------------

Mallet::Mallet(Site s, double t0_, double impulse, double contact_time) : Exciter(s), t0(t0_), J(impulse), tc(contact_time) {
	if (!(contact_time > 0.0)) throw std::invalid_argument("Mallet: contact time must be > 0");
}

// F(t) = F0 sin(pi (t - t0) / tc) on [t0, t0 + tc], F0 = pi J / (2 tc) so that its integral is J.
// Sampled at the middle of each step, which keeps the delivered impulse at J to second order in dt.
double Mallet::force(double t, double dt, double, double, double, double) {
	const double tm = t + 0.5 * dt - t0;
	if (tm < 0.0 || tm > tc) return 0.0;
	return std::numbers::pi * J / (2.0 * tc) * std::sin(std::numbers::pi * tm / tc);
}

// ---- Hammer ----------------------------------------------------------------------------------

Hammer::Hammer(Site s, double mass, double stiffness, double exponent, double speed, double t0_)
	: Exciter(s), M(mass), K(stiffness), p(exponent), v(speed), t0(t0_) {
	if (!(mass > 0.0) || !(stiffness > 0.0) || !(exponent >= 1.0))
		throw std::invalid_argument("Hammer: need mass > 0, stiffness > 0, exponent >= 1");
}

// Over one step the hammer moves y + v dt - F dt^2 / 2M (constant force F), the part's point to
// free_y + gain_y F. The felt's compression at the end of the step is then
//     d(F) = y + v dt - F dt^2 / 2M - free_y - gain_y F,
// which falls as F grows, so F = K max(d(F), 0)^p has exactly one solution in [0, K d(0)^p].
double Hammer::force(double t, double dt, double free_y, double, double gain_y, double) {
	if (t < t0) return 0.0;
	if (!started) {  // place the hammer so that it just touches at the end of this step
		started = true;
		y = free_y - v * dt;
	}
	auto d = [&](double F) { return y + v * dt - F * dt * dt / (2.0 * M) - free_y - gain_y * F; };
	double F = 0.0;
	const double d0 = d(0.0);
	if (d0 > 0.0) {
		const double Fmax = K * std::pow(d0, p);
		auto g = [&](double f) { return f - K * std::pow(std::max(d(f), 0.0), p); };
		F = (g(Fmax) <= 0.0) ? Fmax : brent(g, 0.0, Fmax, 1e-14 * Fmax, std::size_t(200));
	}
	y += v * dt - F * dt * dt / (2.0 * M);
	v -= F * dt / M;
	in_contact = F > 0.0;
	if (in_contact) last_contact = t;
	return F_now = F;
}

bool Hammer::finished(double t) const {
	// Moving away and out of contact for 20 ms: it is not coming back
	return started && !in_contact && v <= 0.0 && t > last_contact + 0.02;
}

// ---- Bow -------------------------------------------------------------------------------------

Bow::Bow(Site s, double bow_speed, double normal_force, double mu_static, double mu_dynamic, double v0_,
         double t_start_, double t_stop_)
	: Exciter(s), vb(bow_speed), N(normal_force), mu_s(mu_static), mu_d(mu_dynamic), v0(v0_),
	  t_start(t_start_), t_stop(t_stop_) {
	if (!(mu_static >= mu_dynamic) || !(mu_dynamic >= 0.0) || !(v0_ > 0.0))
		throw std::invalid_argument("Bow: need mu_static >= mu_dynamic >= 0 and v0 > 0");
}

// The point's velocity at the end of the step is free_v + gain_v F. Sticking needs
//     F_stick = (vb - free_v) / gain_v,   |F_stick| <= mu_s N.
// Otherwise it slides, in the direction s = sign(F_stick) the bow pulls, with
//     F = s mu(dv(F)) N,   dv(F) = free_v + gain_v F - vb,   F between s mu_d N and s mu_s N.
// That equation can have up to three roots; scan for them and keep the one nearest the last force.
double Bow::force(double t, double, double, double free_v, double, double gain_v) {
	if (t < t_start || t > t_stop || N <= 0.0) { last = 0.0; stick = true; return 0.0; }
	const double F_stick = (vb - free_v) / gain_v;
	if (std::abs(F_stick) <= mu_s * N) {
		stick = true;
		return last = F_stick;
	}
	stick = false;
	const double s = F_stick > 0.0 ? 1.0 : -1.0;
	auto h = [&](double F) { return F - s * mu(free_v + gain_v * F - vb) * N; };
	const double lo = s * mu_d * N, hi = s * mu_s * N;
	const int samples = 32;
	double best = hi, best_dist = std::numeric_limits<double>::infinity();
	double x0 = lo, h0 = h(lo);
	for (int i = 1; i <= samples; ++i) {
		const double x1 = lo + (hi - lo) * i / samples, h1 = h(x1);
		if (h0 == 0.0 || h0 * h1 < 0.0) {
			const double r = (h0 == 0.0) ? x0 : brent(h, x0, x1, 1e-14 * std::abs(N) + 1e-300, std::size_t(100));
			if (std::abs(r - last) < best_dist) { best = r; best_dist = std::abs(r - last); }
		}
		x0 = x1; h0 = h1;
	}
	return last = best;
}

// ---- Reed ------------------------------------------------------------------------------------

Reed::Reed(Site s, double mouth_pressure, double closing_pressure, double open_area, double rho_)
	: Exciter(s), p_m(mouth_pressure), P_M(closing_pressure), A(open_area), rho(rho_) {
	if (!(closing_pressure > 0.0) || !(open_area > 0.0)) throw std::invalid_argument("Reed: need closing pressure and open area > 0");
}

double Reed::flow_of(double dp) const {
	if (dp >= P_M) return 0.0;
	return A * (1.0 - dp / P_M) * std::sqrt(2.0 * std::abs(dp) / rho) * (dp < 0.0 ? -1.0 : 1.0);
}

// The mouthpiece pressure at the end of the step is free_v + gain_v U, so dp must satisfy
//     h(dp) = dp + gain_v U(dp) - (p_m - free_v) = 0.
// h < 0 below c0 - P_M and > 0 above max(c0, P_M) + ... (where U = 0), so the scan brackets every root.
double Reed::force(double, double, double, double free_v, double, double gain_v) {
	const double c0 = p_m - free_v;
	auto h = [&](double dp) { return dp + gain_v * flow_of(dp) - c0; };
	const double lo = std::min(c0, 0.0) - P_M, hi = std::max(c0, P_M) + P_M;
	const int samples = 128;
	double best = c0, best_dist = std::numeric_limits<double>::infinity();
	double x0 = lo, h0 = h(lo);
	for (int i = 1; i <= samples; ++i) {
		const double x1 = lo + (hi - lo) * i / samples, h1 = h(x1);
		if (h0 == 0.0 || h0 * h1 < 0.0) {
			const double r = (h0 == 0.0) ? x0 : brent(h, x0, x1, 1e-12 * P_M, std::size_t(100));
			if (std::abs(r - last_dp) < best_dist) { best = r; best_dist = std::abs(r - last_dp); }
		}
		x0 = x1; h0 = h1;
	}
	last_dp = best;
	return U = flow_of(best);
}

double Reed::open_area(double zeta, double Z0, double closing_pressure, double rho) {
	if (!(zeta > 0.0) || !(Z0 > 0.0) || !(closing_pressure > 0.0) || !(rho > 0.0)) throw std::invalid_argument("Reed::open_area: need zeta, Z0, closing_pressure, rho > 0");
	return zeta / (Z0 * std::sqrt(2.0 / (rho * closing_pressure)));
}

double Reed::threshold(double zeta, double Z0, double Z_peak) {
	if (!(zeta > 0.0) || !(Z0 > 0.0) || !(Z_peak > 0.0)) throw std::invalid_argument("Reed::threshold: need zeta, Z0, Z_peak > 0");
	const double loss = Z0 / (zeta * Z_peak);
	if (!(loss < 1.0)) throw std::domain_error("Reed::threshold: the reed shuts before the pipe sounds");
	return brent([loss](double x) { return (3.0 * x - 1.0) / (2.0 * std::sqrt(x)) - loss; }, 0.3, 1.0, 1e-12, std::size_t(100));
}

// ---- Rattle and Damper ------------------------------------------------------------------------

Rattle::Rattle(Site s, double mass, double preload, double stiffness, double damping)
	: Exciter(s), M(mass), F0(preload), K(stiffness), R(damping), z(-preload / stiffness) {
	if (!(mass > 0.0) || !(preload >= 0.0) || !(stiffness > 0.0) || !(damping >= 0.0))
		throw std::invalid_argument("Rattle: need mass, stiffness > 0 and preload, damping >= 0");
}

// Over one step the mass goes to z + v dt + (F - F0) dt^2 / 2M under a contact force F, and the part's point to
// free_y - gain_y (F - F0). Both are linear in F, and so is the law F = K pen + R pen', so F follows directly.
double Rattle::force(double, double dt, double free_y, double free_v, double gain_y, double gain_v) {
	const double zf = z + v * dt - 0.5 * F0 / M * dt * dt, vf = v - F0 / M * dt;
	const double pen = free_y + gain_y * F0 - zf, rate = free_v + gain_v * F0 - vf;
	double F = 0.0;
	if (pen > 0.0) F = std::max(0.0, (K * pen + R * rate) / (1.0 + K * (gain_y + 0.5 * dt * dt / M) + R * (gain_v + dt / M)));
	z = zf + 0.5 * F * dt * dt / M;
	v = vf + F * dt / M;
	return push = F0 - F;
}

void Damper::set_resistance(double resistance) {
	if (!(resistance >= 0.0)) throw std::invalid_argument("Damper: resistance must be >= 0");
	R = resistance;
}

// ---- Instrument ------------------------------------------------------------------------------

Instrument::Instrument(double sample_rate) : fs(sample_rate) {
	if (!(sample_rate > 0.0)) throw std::invalid_argument("Instrument: sample rate must be > 0");
}

std::size_t Instrument::add_part(ModalModel model) {
	banks.emplace_back(std::move(model), 1.0 / fs);
	joints_dirty = true;
	return banks.size() - 1;
}

Site Instrument::at(std::size_t part, const Point& p) {
	ModalBank& b = banks.at(part);
	for (std::size_t i = 0; i < b.points(); ++i) {
		const Point& q = b.point(i);
		if (q.x == p.x && q.y == p.y && q.z == p.z) return { part, i };
	}
	return { part, b.add_point(p) };
}

void Instrument::check_site(const Site& s, const char* who) const {
	if (s.part >= banks.size())
		throw std::out_of_range(std::string(who) + ": no part " + std::to_string(s.part));
	if (s.point >= banks[s.part].points())
		throw std::out_of_range(std::string(who) + ": part " + std::to_string(s.part) + " has no point "
		                        + std::to_string(s.point) + " (register points with at())");
}

void Instrument::connect(Site a, Site b) {
	check_site(a, "Instrument::connect");
	check_site(b, "Instrument::connect");
	joints.push_back({ a, b, 0.0, 0.0, true });
	joints_dirty = true;
}

void Instrument::connect(Site a, Site b, double stiffness, double damping) {
	check_site(a, "Instrument::connect");
	check_site(b, "Instrument::connect");
	if (!(stiffness >= 0.0) || !(damping >= 0.0))
		throw std::invalid_argument("Instrument::connect: stiffness and damping must be >= 0");
	joints.push_back({ a, b, stiffness, damping, false });
	joints_dirty = true;
}

std::size_t Instrument::add_contact(Site a, Site b, double stiffness, double damping, double gap) {
	check_site(a, "Instrument::add_contact");
	check_site(b, "Instrument::add_contact");
	if (!(stiffness > 0.0) || !(damping >= 0.0) || !std::isfinite(gap))
		throw std::invalid_argument("Instrument::add_contact: need stiffness > 0, damping >= 0 and a finite gap");
	const double steady = std::max(0.0, -stiffness * gap);
	contacts.push_back({ a, b, stiffness, damping, gap, gap, steady, steady });
	return contacts.size() - 1;
}

void Instrument::set_gap(std::size_t contact, double gap) {
	if (!std::isfinite(gap)) throw std::invalid_argument("Instrument::set_gap: the gap must be finite");
	contacts.at(contact).gap = gap;
}

void Instrument::push(const Site& s, double F) {
	banks[s.part].correct(s.point, F);
	if (keep_pushes) pushes.emplace_back(s, F);
}

void Instrument::attach(std::unique_ptr<Exciter> e) {
	const Site s = e->site();
	check_site(s, "Instrument::add (exciter)");
	const ModalBank& b = banks[s.part];
	const double gr = b.residual_compliance(s.point, s.point);
	const double gy = b.gain_y(s.point, s.point) + gr, gv = b.gain_v(s.point, s.point);
	active.push_back({ std::move(e), gy, gv, gr, 0.0, 0.0 });
}

void Instrument::retune(std::size_t part, double scale) {
	ModalBank& b = banks.at(part);
	if (scale == b.frequency_scale()) return;
	b.set_frequency_scale(scale);
	for (auto& a : active) {
		const Site s = a.e->site();
		if (s.part != part) continue;
		a.gr = b.residual_compliance(s.point, s.point);
		a.gy = b.gain_y(s.point, s.point) + a.gr;
		a.gv = b.gain_v(s.point, s.point);
	}
	for (const auto& j : joints)
		if (j.a.part == part || j.b.part == part) { joints_dirty = true; break; }

	if (!mics_dirty)
		for (auto& m : mics)
			for (auto& hr : m.hears)
				if (hr.part == part && std::abs(scale / hr.scale - 1.0) > mic_retune_tolerance) hearing_gains(m, hr);
}

void Instrument::pluck(Site s, double height) {
	check_site(s, "Instrument::pluck");
	for (const auto& j : joints)
		if (j.a.part == s.part || j.b.part == s.part) { pluck_joined(s, height); return; }
	banks[s.part].pluck(s.point, height);
}

void Instrument::strike(Site s, double impulse) {
	check_site(s, "Instrument::strike");
	banks[s.part].apply_impulse(s.point, impulse);
}

// Whole static compliance between two sites [m/N]: kept modes plus the left-out modes' residual
// flexibility (zero across parts: parts only feel each other through joints)
double Instrument::compliance(const Site& i, const Site& j) const {
	if (i.part != j.part) return 0.0;
	const ModalBank& b = banks[i.part];
	return b.modal_compliance(i.point, j.point) + b.residual_compliance(i.point, j.point);
}

// The joined system's static shape under a point force at s, solved for the force that lifts s by
// `height`. Unknowns: the pluck force P and one force f_c per joint (on b: +f_c, on a: -f_c, as in
// step()). A site's displacement is linear in them through the static compliances. Equations:
//     y(s) = height
//     rigid joint c:           y(a_c) - y(b_c) = 0
//     spring joint c:          f_c - K_c (y(a_c) - y(b_c)) = 0       (static: the damper carries nothing)
// Then each force's static deflection is added to its part (ModalBank::apply_static_force), and the
// pluck force is released at once, as in ModalBank::pluck.
//
// Releasing it also releases the left-out modes' share of its deflection (they answer a force at once),
// so the joint forces at the first instant are not quite the held f_c. joint_force (F_k, which the
// trapezoidal step averages with) is therefore set from the joints' own instantaneous law, the one
// step() maintains: P F = K Delta_m + R Delta_m' (K = -1, R = 0 on rigid rows), with Delta_m the kept
// modes' stretch as it now stands. Where P is singular (a rigid joint between parts with no residual
// flexibility, whose row does not use F_k at all) the held forces are added instead.
void Instrument::pluck_joined(Site s, double height) {
	if (joints_dirty) {
		build_joint_solver();
		if (joint_force.size() != joints.size()) joint_force.assign(joints.size(), 0.0);
	}
	const std::size_t n = joints.size();
	// y(u) per unit of unknown k (k = 0: pluck force; k = c + 1: joint c's force)
	auto y_per = [&](const Site& u, std::size_t k) {
		if (k == 0) return compliance(u, s);
		const Joint& j = joints[k - 1];
		return compliance(u, j.b) - compliance(u, j.a);
	};
	linalg::Matrix M(n + 1, n + 1);
	linalg::Vector rhs(n + 1, 0.0);
	for (std::size_t k = 0; k <= n; ++k) M(0, k) = y_per(s, k);
	rhs[0] = height;
	for (std::size_t c = 0; c < n; ++c) {
		const Joint& j = joints[c];
		for (std::size_t k = 0; k <= n; ++k) {
			const double stretch = y_per(j.a, k) - y_per(j.b, k);
			M(c + 1, k) = j.rigid ? stretch : (k == c + 1 ? 1.0 : 0.0) - j.K * stretch;
		}
	}
	linalg::Vector x;
	try {
		x = linalg::solve(M, rhs);
	} catch (const std::runtime_error&) {
		throw std::invalid_argument("Instrument::pluck: the joined system cannot be lifted at this point "
		                            "(nothing there moves under a force, or the joints hold it rigidly)");
	}
	banks[s.part].apply_static_force(s.point, x[0]);
	for (std::size_t c = 0; c < n; ++c) {
		const Joint& j = joints[c];
		banks[j.a.part].apply_static_force(j.a.point, -x[c + 1]);
		banks[j.b.part].apply_static_force(j.b.point, x[c + 1]);
	}
	linalg::Vector law(n, 0.0);
	for (std::size_t c = 0; c < n; ++c) {
		const Joint& j = joints[c];
		const ModalBank &A = banks[j.a.part], &B = banks[j.b.part];
		const double dy = A.displacement(j.a.point) - B.displacement(j.b.point);
		const double dv = A.velocity(j.a.point) - B.velocity(j.b.point);
		law[c] = j.rigid ? -dy : j.K * dy + j.R * dv;
	}
	try {
		joint_force = linalg::solve(joint_P, law);
	} catch (const std::runtime_error&) {
		for (std::size_t c = 0; c < n; ++c) joint_force[c] += x[c + 1];
	}
}

std::size_t Instrument::add_pickup(Site s, Measure what, double gain, std::size_t channel) {
	check_site(s, "Instrument::add_pickup");
	pickups.push_back({ s, what, gain, channel });
	if (out.size() <= channel) out.resize(channel + 1, 0.0);
	return pickups.size() - 1;
}

void Instrument::set_radiator(std::size_t p, std::shared_ptr<const acoustics::Radiator> r) {
	if (!r || r->modes() != banks.at(p).modes()) throw std::invalid_argument("Instrument::set_radiator: radiator must cover every mode of the part");
	if (radiators.size() < banks.size()) radiators.resize(banks.size());
	radiators[p] = std::move(r);
	mics_dirty = true;
}

std::size_t Instrument::add_microphone(const acoustics::Microphone& mic, std::size_t channel, Air air) {
	Mic m{ mic, channel, air, {}, std::mt19937(mic.seed), {} };
	mics.push_back(std::move(m));
	keep_pushes = keep_pushes || mic.hears_pushes;
	if (out.size() <= channel) out.resize(channel + 1, 0.0);
	mics_dirty = true;
	return mics.size() - 1;
}

void Instrument::build_microphones() {
	mics_dirty = false;
	for (auto& m : mics) {
		m.hears.clear();
		for (std::size_t p = 0; p < radiators.size() && p < banks.size(); ++p) {
			if (!radiators[p]) continue;
			const auto& r = *radiators[p];
			const Point o = r.reference(), x = m.spec.position;
			const double R0 = std::sqrt((x.x - o.x) * (x.x - o.x) + (x.y - o.y) * (x.y - o.y) + (x.z - o.z) * (x.z - o.z));
			const std::size_t D = std::size_t(std::llround(R0 / m.air.get_c() * fs));
			Hearing hr{ p, {}, {}, std::vector<double>(D + 1, 0.0), 0, 1.0 };
			hearing_gains(m, hr);
			m.hears.push_back(std::move(hr));
		}
	}
}

// Each mode's complex gain from modal velocity to microphone signal, at the frequency the mode rings
// at NOW (as built x the part's frequency scale). The bulk delay D (the delay line's length minus one)
// depends only on geometry, so a retune leaves the delay line and its contents alone.
void Instrument::hearing_gains(const Mic& m, Hearing& hr) const {
	const ModalBank& b = banks[hr.part];
	const ModalModel& mm = b.model();
	const auto& r = *radiators[hr.part];
	const double s = b.frequency_scale(), D = double(hr.line.size() - 1);
	hr.gr.assign(mm.count(), 0.0);
	hr.gi.assign(mm.count(), 0.0);
	for (std::size_t n = 0; n < mm.count(); ++n) {
		const double w = mm.omega(n) * s;
		acoustics::Complex pr;
		std::array<acoustics::Complex, 3> grad;
		r.field(n, w, m.spec.position, pr, grad);
		const acoustics::Complex G = acoustics::microphone_gain(m.spec, w, m.air, pr, grad) * std::polar(1.0, w * D / fs);
		hr.gr[n] = G.real();
		hr.gi[n] = G.imag();
	}
	hr.scale = s;
	hr.push.clear();
}

double Instrument::gain(const Site& i, const Site& j, bool velocity) const {
	if (i.part != j.part) return 0.0;
	const ModalBank& b = banks[i.part];
	return velocity ? b.gain_v(i.point, j.point) : b.gain_y(i.point, j.point);
}

double Instrument::residual(const Site& i, const Site& j) const {
	return i.part == j.part ? banks[i.part].residual_compliance(i.point, j.point) : 0.0;
}

// Unknowns: one force F_c per joint (on b: +F_c, on a: -F_c). Each joint's stretch is
// Delta = y(a) - y(b). The parts' modes give it as Delta_m, and the left-out modes add a quasi-static
// part Dres F (Dres from the residual flexibilities, zero where a part has none). With
//     D_cd = [g(a_c, b_d) - g(a_c, a_d)] - [g(b_c, b_d) - g(b_c, a_d)]
// (g: the gain between two sites; zero across parts) built from modal gains (D, Dv) or residual
// flexibilities (Dres), each joint's force obeys, at every instant,
//     rigid:          Dres_c F + Delta_m,c = 0               (the total stretch is zero)
//     spring-damper:  F_c - K_c (Dres_c F) = K_c Delta_m,c + R_c Delta_m,c'
// i.e.  P F(t) = (K Delta_m + R Delta_m')(t)  with K = -1, R = 0 on rigid rows.
//
// The force held over a step is the trapezoidal average of its values at the two ends,
//     F_held = (F_k + F_{k+1}) / 2,   Delta_m(k+1) = Delta_pred + D F_held,   Delta_m'(k+1) = ... + Dv F_held
// so  (2P - K D - R Dv) F_held = K Delta_pred + R Delta_pred' + P F_k,   then  F_{k+1} = 2 F_held - F_k.
// Being symmetric in time, this neither adds nor removes energy. A rigid joint between parts with no
// residual flexibility has P = 0 on its row, and the row reduces to Delta_m(k+1) = 0.
void Instrument::build_joint_solver() {
	const std::size_t n = joints.size();
	linalg::Matrix A(n, n);
	joint_P = linalg::Matrix(n, n);
	joint_Dres = linalg::Matrix(n, n);
	for (std::size_t c = 0; c < n; ++c)
		for (std::size_t d = 0; d < n; ++d) {
			const Joint &jc = joints[c], &jd = joints[d];
			auto D = [&](auto g) { return (g(jc.a, jd.b) - g(jc.a, jd.a)) - (g(jc.b, jd.b) - g(jc.b, jd.a)); };
			const double Dy = D([&](const Site& x, const Site& y) { return gain(x, y, false); });
			const double Dv = D([&](const Site& x, const Site& y) { return gain(x, y, true); });
			const double Dr = D([&](const Site& x, const Site& y) { return residual(x, y); });
			const double K = jc.rigid ? -1.0 : jc.K, R = jc.rigid ? 0.0 : jc.R;
			const double P = jc.rigid ? Dr : (c == d ? 1.0 : 0.0) - jc.K * Dr;
			joint_P(c, d) = P;
			joint_Dres(c, d) = Dr;
			A(c, d) = 2.0 * P - K * Dy - R * Dv;
		}
	joint_inverse = linalg::Matrix(n, n);
	for (std::size_t k = 0; k < n; ++k) {
		linalg::Vector e(n, 0.0);
		e[k] = 1.0;
		const linalg::Vector col = linalg::solve(A, e);
		for (std::size_t i = 0; i < n; ++i) joint_inverse(i, k) = col[i];
	}
	joints_dirty = false;
}

void Instrument::step() {
	pushes.clear();
	for (auto& b : banks) b.predict();

	for (auto& a : active) {
		const Site s = a.e->site();
		ModalBank& b = banks[s.part];
		double free_v = b.predicted_velocity(s.point), gv = a.gv;
		if (a.gr != 0.0 && a.e->feels_residual_rate()) {  // G dF/dt, F' ~ (3 F - 4 F_1 + F_2) / 2 dt
			free_v -= a.gr * (4.0 * a.last - a.last2) / (2.0 * dt());
			gv += 1.5 * a.gr / dt();
		}
		const double F = a.e->force(t, dt(), b.predicted_displacement(s.point), free_v, a.gy, gv);
		a.last2 = a.last;
		a.last = F;
		if (F != 0.0) push(s, F);
	}

	// Contacts: the overlap and its rate at the end of the step are linear in the force F between the two points
	for (auto& c : contacts) {
		const ModalBank &A = banks[c.a.part], &B = banks[c.b.part];
		const double gy = gain(c.a, c.a, false) + gain(c.b, c.b, false) - 2.0 * gain(c.a, c.b, false);
		const double gv = gain(c.a, c.a, true) + gain(c.b, c.b, true) - 2.0 * gain(c.a, c.b, true);
		const double pen = B.predicted_displacement(c.b.point) - A.predicted_displacement(c.a.point) - c.gap + gy * c.steady;
		const double rate = B.predicted_velocity(c.b.point) - A.predicted_velocity(c.a.point) + (c.before - c.gap) / dt() + gv * c.steady;
		c.F = pen > 0.0 ? std::max(0.0, (c.K * pen + c.R * rate) / (1.0 + c.K * gy + c.R * gv)) : 0.0;
		c.before = c.gap;
		if (c.F != c.steady) {
			push(c.a, c.F - c.steady);
			push(c.b, c.steady - c.F);
		}
	}

	if (!joints.empty()) {
		if (joints_dirty) {
			build_joint_solver();
			if (joint_force.size() != joints.size()) joint_force.assign(joints.size(), 0.0);
		}
		const std::size_t n = joints.size();
		linalg::Vector rhs = joint_P * joint_force;  // P F_k
		for (std::size_t c = 0; c < n; ++c) {
			const Joint& j = joints[c];
			const ModalBank &A = banks[j.a.part], &B = banks[j.b.part];
			const double dy = A.predicted_displacement(j.a.point) - B.predicted_displacement(j.b.point);
			if (j.rigid) {
				rhs[c] -= dy;
			} else {
				const double dv = A.predicted_velocity(j.a.point) - B.predicted_velocity(j.b.point);
				rhs[c] += j.K * dy + j.R * dv;
			}
		}
		const linalg::Vector F = joint_inverse * rhs;  // held over this step
		for (std::size_t c = 0; c < n; ++c) {
			push(joints[c].a, -F[c]);
			push(joints[c].b, F[c]);
			joint_force[c] = 2.0 * F[c] - joint_force[c];  // F_{k+1}
		}
	}

	for (auto& b : banks) b.commit();
	t += dt();

	std::fill(out.begin(), out.end(), 0.0);
	for (const auto& p : pickups) {
		const ModalBank& b = banks[p.s.part];
		out[p.channel] += p.gain * (p.what == Measure::Displacement ? b.displacement(p.s.point) : b.velocity(p.s.point));
	}
	if (mics_dirty) build_microphones();
	for (auto& m : mics) {
		double s = 0.0;
		for (auto& hr : m.hears) {
			const ModalBank& b = banks[hr.part];
			const ModalModel& mm = b.model();
			const double scale = b.frequency_scale();  // the quarter-period term needs the frequency it rings at now
			double now = 0.0;
			if (hr.at != scale) {
				hr.w2.resize(hr.gr.size()); hr.al.resize(hr.gr.size()); hr.wd.resize(hr.gr.size());
				for (std::size_t n = 0; n < hr.gr.size(); ++n) {
					const double w = mm.omega(n) * scale, al = mm.decay_rate(n);
					hr.w2[n] = w * w;
					hr.al[n] = al;
					hr.wd[n] = w > al ? std::sqrt(w * w - al * al) : 0.0;
				}
				hr.at = scale;
			}
			for (std::size_t n = 0; n < hr.gr.size(); ++n) {
				const double v = b.modal_velocity(n);
				now += hr.gr[n] * v;
				if (hr.wd[n] > 0.0)  // the quarter-period-shifted velocity of a decaying sinusoid (see header)
					now -= hr.gi[n] * (hr.w2[n] * b.modal_displacement(n) + hr.al[n] * v) / hr.wd[n];
			}
			if (m.spec.hears_pushes)  // F phi / m in the acceleration, see Microphone
				for (const auto& [site, F] : pushes) {
					if (site.part != hr.part) continue;
					for (std::size_t i = hr.push.size(); i < b.points(); ++i) {
						double g = 0.0;
						for (std::size_t n = 0; n < hr.gi.size(); ++n)
							if (hr.wd[n] > 0.0) g += hr.gi[n] * b.shape_at(i, n) / (mm.modal_mass(n) * hr.wd[n]);
						hr.push.push_back(g);
					}
					now += hr.push[site.point] * F;
				}
			// delay line of length D + 1: write now, read the value written D samples ago
			hr.line[hr.pos] = now;
			hr.pos = (hr.pos + 1) % hr.line.size();
			s += hr.line[hr.pos];
		}
		const auto& sp = m.spec;
		double volts = sp.sensitivity * s + sp.sensitivity * 20e-6 * std::pow(10.0, sp.self_noise_dba / 20.0) * m.noise(m.rng);
		const double clip = std::abs(sp.sensitivity) * std::sqrt(2.0) * 20e-6 * std::pow(10.0, sp.max_spl / 20.0);
		out[m.channel] += std::clamp(volts, -clip, clip);
	}

	// finished exciters leave the active list but are not destroyed: references from add() stay valid
	for (auto& a : active)
		if (a.e->finished(t)) retired.push_back(std::move(a.e));
	active.erase(std::remove_if(active.begin(), active.end(), [](const Active& a) { return !a.e; }), active.end());
}

std::vector<std::vector<float>> Instrument::render(std::size_t samples) {
	std::vector<std::vector<float>> y(out.size(), std::vector<float>(samples, 0.0f));
	for (std::size_t k = 0; k < samples; ++k) {
		step();
		for (std::size_t c = 0; c < out.size(); ++c) y[c][k] = static_cast<float>(out[c]);
	}
	return y;
}

double Instrument::energy() const {
	double E = 0.0;
	for (const auto& b : banks) E += b.energy();
	const std::size_t n = joints.size();
	if (n == 0 || joint_force.size() != n) return E;
	// Strain energy of the left-out modes, -1/2 F^T Dres F, and of the springs, 1/2 K Delta_total^2
	const linalg::Vector DF = joint_Dres * joint_force;
	for (std::size_t c = 0; c < n; ++c) {
		E -= 0.5 * joint_force[c] * DF[c];
		const Joint& j = joints[c];
		if (!j.rigid) {
			const double dy = banks[j.a.part].displacement(j.a.point) - banks[j.b.part].displacement(j.b.point) + DF[c];
			E += 0.5 * j.K * dy * dy;
		}
	}
	return E;
}

} // namespace audphys
