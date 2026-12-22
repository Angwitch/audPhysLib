#pragma once
// ---- Modal models and their simulation ---------------------------------------------------------
//
// Every vibrating part in the library -- string, bar, membrane, plate, pipe, a shape you mesh
// yourself, or a set of measured resonances -- is described the same way, as a sum of modes:
//
//     y(p, t) = sum_n q_n(t) phi_n(p)
//     m_n (q_n'' + 2 a_n q_n' + w_n^2 q_n) = sum_points phi_n(p_i) F_i(t)
//
//   w_n     undamped angular frequency of mode n [rad/s]
//   a_n     decay rate [1/s]: a free mode's amplitude falls as e^(-a_n t)
//   m_n     modal mass [kg]: m_n = integral of (density) phi_n^2 over the part
//   phi_n   mode shape, evaluated at any point p of the part
//
// A ModalModel holds these numbers; a ModalBank runs one at a fixed time step. Parts produce
// ModalModels (strings::modal_model, bars::modal_model, ...), and an Instrument (instrument.hpp)
// runs several banks together, joined by connections and driven by exciters.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace audphys {

// A position on a part, in metres, in that part's own frame. A string or bar uses x only (distance
// from its first end); a membrane or plate uses x and y.
struct Point {
	double x = 0.0, y = 0.0, z = 0.0;
};

class ModalModel {
public:
	using Shape = std::function<double(std::size_t mode, const Point& p)>;
	using Compliance = std::function<double(const Point& p, const Point& q)>;

	ModalModel() = default;
	// All three vectors must have the same length. shape(n, p) gives phi_n at p.
	ModalModel(std::vector<double> omega, std::vector<double> decay_rate, std::vector<double> modal_mass, Shape shape);

	std::size_t count() const { return w.size(); }
	double omega(std::size_t n) const { return w[n]; }                 // [rad/s]
	double decay_rate(std::size_t n) const { return a[n]; }            // [1/s]
	double decay_time(std::size_t n) const { return 1.0 / a[n]; }      // [s], infinite without loss
	double modal_mass(std::size_t n) const { return m[n]; }            // [kg]
	double shape(std::size_t n, const Point& p) const { return phi(n, p); }

	// Damping is kept separate from the part's geometry so it can be swapped:
	void set_decay_rate(std::size_t n, double rate);  // one mode
	void set_loss_factor(double eta);                 // every mode: a_n = eta w_n / 2 (eta = 1 / Q)

	// The modes with w_n <= omega_max, in their original order
	ModalModel truncated(double omega_max) const;

	// Optional: the part's exact static compliance G(p, q), the displacement at p under a steady unit
	// force at q [m/N]. A truncated set of modes is too stiff at a point that is pushed on: the left-out
	// modes would have added sum_{n > N} phi_n(p) phi_n(q) / (m_n w_n^2) of flexibility. Far above
	// their frequencies those modes answer a force at once, so that missing flexibility can be added as
	// a quasi-static spring wherever the part is joined or struck ("residual flexibility"). With it,
	// joined parts converge to the right frequencies with far fewer modes.
	void set_static_compliance(Compliance g) { G = std::move(g); }
	bool has_static_compliance() const { return static_cast<bool>(G); }
	double static_compliance(const Point& p, const Point& q) const { return G ? G(p, q) : 0.0; }

private:
	std::vector<double> w, a, m;
	Shape phi;
	Compliance G;
};

// Runs a ModalModel at time step dt. Each mode carries its displacement q and velocity v and is
// advanced with the exact solution of its equation for a force held constant over the step, so the
// result does not depend on dt except through how often the force is sampled, at any damping
// (light, critical or heavy).
//
// Forces act at points registered with add_point. Within one step:
//     apply_force(...)   forces for this step (held constant over it)
//     step()             advance
// or, for the Instrument's coupled solve, the same step in three phases:
//     predict()          the next state under the forces applied so far
//     correct(point, F)  add one more force to that prediction (exact: the step is linear in force)
//     commit()           make the prediction the new state
class ModalBank {
public:
	ModalBank(ModalModel model, double dt);

	const ModalModel& model() const { return mm; }
	std::size_t modes() const { return mm.count(); }
	double dt() const { return h; }

	// Register a point; returns its index for the calls below. phi_n there is computed once.
	std::size_t add_point(const Point& p);
	std::size_t points() const { return phi.size(); }
	const Point& point(std::size_t i) const { return where[i]; }
	double shape_at(std::size_t i, std::size_t n) const { return phi[i][n]; }  // phi_n at point i, as registered

	double displacement(std::size_t i) const;   // y at point i now [m]
	double velocity(std::size_t i) const;       // y' at point i now [m/s]
	double energy() const;                      // sum of 1/2 m_n (v_n^2 + w_n^2 q_n^2) [J]
	double modal_displacement(std::size_t n) const { return q[n]; }  // q_n now
	double modal_velocity(std::size_t n) const { return v[n]; }      // q_n' now

	// Excitations (they add to whatever the part is already doing)
	void apply_force(std::size_t i, double F);  // [N] during the next step
	void apply_impulse(std::size_t i, double J);// [N s] now: an instant change of velocity
	// Displace by h [m] at point i into the part's own static shape under a point force there,
	// with no added velocity: the general "pluck". For a string that shape is the familiar
	// triangle; for a bar, the bent shape of a tine held down by a finger.
	void pluck(std::size_t i, double h);
	void reset();                               // back to rest

	// Multiply every mode's frequency by s (relative to the model; 1 = as built), keeping the motion and
	// the decay rates: a part whose stopped length or tension changes while it sounds (vibrato, a
	// slide, a bend). The static stiffness scales with s^2, as for a tension change. Cheap enough to
	// call every few samples; Instrument::retune also refreshes what the instrument caches.
	void set_frequency_scale(double s);
	double frequency_scale() const { return scale; }

	void step() { predict(); commit(); }
	void predict();
	void correct(std::size_t i, double F);
	void commit();
	double predicted_displacement(std::size_t i) const;
	double predicted_velocity(std::size_t i) const;

	// How much the displacement (velocity) at point i, at the end of a step, changes per newton of
	// force at point j held over that step. Constant for a given dt.
	double gain_y(std::size_t i, std::size_t j) const;
	double gain_v(std::size_t i, std::size_t j) const;
	// Flexibility between points i and j missing from the kept modes: G(p_i, p_j) - sum phi_i phi_j / (m w^2),
	// or 0 if the model has no static compliance [m/N]
	double residual_compliance(std::size_t i, std::size_t j) const;
	// Flexibility between points i and j carried by the kept modes alone, at the current frequency
	// scale: sum phi_i phi_j / (m (w s)^2) [m/N]. Together with residual_compliance it is the part's
	// whole static compliance G(p_i, p_j).
	double modal_compliance(std::size_t i, std::size_t j) const;
	// Add the kept modes' static deflection under a steady force F [N] at point i, with no velocity:
	// q_n += phi_n(p_i) F / (m_n (w_n s)^2). pluck() is this with F chosen for a height; the Instrument
	// uses it to pluck joined parts, where several forces act at once. Call before predict().
	void apply_static_force(std::size_t i, double F);

private:
	double sum(const std::vector<double>& x, std::size_t i) const;
	void coefficients();

	ModalModel mm;
	double h, scale = 1.0;
	std::vector<double> A11, A12, A21, A22, B1, B2;  // per mode: state map and force map (B includes 1/m)
	std::vector<double> q, v, qn, vn, f;             // state, prediction, pending modal force
	std::vector<std::vector<double>> phi;            // phi[point][mode]
	std::vector<Point> where;
	bool predicted = false;
};

// ---- Unevenness ----------------------------------------------------------------------------
//
// A perfectly regular part has perfectly regular modes; a hammered cymbal or a grained board does not. A small random
// unevenness mixes modes whose frequencies lie close together, so that quiet ones borrow some sound from loud
// ones. For two neighbours of equal modal mass, a relative unevenness e turns them into each other by the angle
//     tan 2 angle = 2 e g w_i w_j / (w_j^2 - w_i^2),   g random in [-1, 1].
// Turns keep the modes orthonormal and leave the frequencies as they are.
struct ModeTurn {
	std::size_t i, j;
	double c, s;  // cosine and sine of the angle
	// Turn any quantity that is linear in the mode shape (a deflection, a sound), given for modes i and j
	template<class T> void apply(T& a, T& b) const { const T t = c * a - s * b; b = s * a + c * b; a = t; }
};
// The turns for modes in rising order, each with up to `reach` modes above it, to be applied in this order. The same
// seed always gives the same part.
std::vector<ModeTurn> uneven_turns(const std::vector<double>& omega, double unevenness, std::size_t reach = 60, std::uint32_t seed = 20);

} // namespace audphys
