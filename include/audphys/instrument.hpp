#pragma once
// ---- Instruments: parts, exciters, connections, pickups ----------------------------------------
//
// An Instrument is assembled, not written:
//
//     Instrument guitar(48000);
//     auto str  = guitar.add_part(strings::modal_model(s, Air(), w_max, End::Fixed, End::Free));
//     auto body = guitar.add_part(oscillators::modal_model(Oscillator(0.1, 4e5, 30)));
//     guitar.connect(guitar.at(str, {L}), guitar.at(body, {}));       // string end on the body
//     guitar.add_pickup(guitar.at(body, {}), Measure::Velocity);
//     guitar.pluck(guitar.at(str, {0.5}), 2e-3);
//     auto out = guitar.render(48000);                                  // one second, per channel
//
// Every sample, in this order:
//   1. each part predicts its next state under the forces already applied
//   2. each exciter reads that prediction at its point and chooses a force (hammer, bow: implicitly,
//      using how much its own force would change the motion at the end of the step)
//   3. all connection forces are solved together, so the joined points move as the joint demands
//      at the end of the step
//   4. every part commits; pickups are read
// The order in 2 and 3 is a splitting: an exciter does not see this step's connection forces, an
// error of order dt that vanishes as the sample rate rises.
//
// Joints use the trapezoidal rule (the force held over a step is the average of its values at the
// step's two ends), which is second-order accurate and conserves energy. Where a part supplies its
// static compliance (strings, oscillators), the flexibility of its left-out modes is added at joints
// and exciters, so joined parts reach the right frequencies with few modes.

#include <cstddef>
#include <memory>
#include <random>
#include <utility>
#include <vector>
#include "acoustics.hpp"
#include "linalg.hpp"
#include "modal.hpp"

namespace audphys {

// A registered point on a part: which part, and which of its points
struct Site {
	std::size_t part = 0;
	std::size_t point = 0;
};

// Something that pushes on a part at one point: a hammer, a mallet, a bow, a finger, a reed.
// Subclass it to make a new one.
class Exciter {
public:
	explicit Exciter(Site s) : where(s) {}
	virtual ~Exciter() = default;
	Site site() const { return where; }

	// Called once per sample, after the free prediction. free_y, free_v: where the point would be
	// (and how fast it would move) at the end of this step without this exciter. gain_y, gain_v: how
	// much one newton, held over the step, adds to each. Returns the force [N], positive toward +y.
	virtual double force(double t, double dt, double free_y, double free_v, double gain_y, double gain_v) = 0;
	// True once it will never push again; the Instrument then drops it.
	virtual bool finished(double /*t*/) const { return false; }
	// True for an exciter that couples through the velocity (the Reed: pressure, for a pipe). The part's
	// residual flexibility G (the modes left out, ModalModel::set_static_compliance) then also moves the
	// point at rate G dF/dt; the Instrument folds it into what force() is given, with the second-order
	// backward difference dF/dt ~ (3 F - 4 F_1 + F_2) / 2 dt (F_1, F_2 the last two forces):
	//     free_v -= G (4 F_1 - F_2) / (2 dt),   gain_v += 3 G / (2 dt)
	// That form is passive (its real part is G (1 - cos w dt)^2 / dt >= 0) and closer in phase to the modal
	// part than the plain (F - F_1) / dt. For a pipe G is the inertance of the modes above omega_max.
	// Default false: those exciters see the modal velocity alone.
	virtual bool feels_residual_rate() const { return false; }

private:
	Site where;
};

// A prescribed half-sine force pulse: total impulse J [N s] over contact_time [s], starting at t0.
// Short contact = hard mallet = bright; long contact = soft mallet = dark. It ignores the part's motion.
class Mallet : public Exciter {
public:
	Mallet(Site s, double t0, double impulse, double contact_time);
	double force(double t, double dt, double, double, double, double) override;
	bool finished(double t) const override { return t > t0 + tc; }
private:
	double t0, J, tc;
};

// A hammer of mass M with a felt tip, F = K compression^p while in contact (p ~ 2-3 for piano felt).
// It travels toward +y at `speed` from t0, starting just touching the part, and may bounce off,
// come back or be struck again by the part, as a real hammer can.
class Hammer : public Exciter {
public:
	Hammer(Site s, double mass, double stiffness, double exponent, double speed, double t0 = 0.0);
	double force(double t, double dt, double free_y, double free_v, double gain_y, double gain_v) override;
	bool finished(double t) const override;
	double position() const { return y; }
	double speed() const { return v; }
	double contact_force() const { return F_now; }  // [N], this step's
private:
	double M, K, p, v, t0;
	double F_now = 0.0;
	double y = 0.0;
	bool started = false, in_contact = false;
	double last_contact = 0.0;
};

// A bow drawn at speed vb [m/s] (toward +y) and pressed with normal force N [N]. Friction:
//     mu(dv) = mu_d + (mu_s - mu_d) v0 / (v0 + |dv|),   dv = part velocity - bow velocity
// The point sticks to the bow while the force that takes is below mu_s N, and slides otherwise.
// When the sliding equation has several solutions the one nearest the last force is taken (the
// usual hysteresis rule), which is what produces stick-slip (Helmholtz) motion.
class Bow : public Exciter {
public:
	Bow(Site s, double bow_speed, double normal_force, double mu_static = 0.8, double mu_dynamic = 0.3,
	    double v0 = 0.1, double t_start = 0.0, double t_stop = 1e300);
	void set_speed(double vb_) { vb = vb_; }
	void set_force(double N_) { N = N_; }
	double force(double t, double dt, double free_y, double free_v, double gain_y, double gain_v) override;
	bool finished(double t) const override { return t > t_stop; }
	bool sticking() const { return stick; }
private:
	double mu(double dv) const { return mu_d + (mu_s - mu_d) * v0 / (v0 + std::abs(dv)); }
	double vb, N, mu_s, mu_d, v0, t_start, t_stop;
	double last = 0.0;
	bool stick = true;
};

// A single reed on a mouthpiece (clarinet, saxophone), quasi-static: the flow through the reed channel is
//     U = A (1 - dp / P_M) sqrt(2 |dp| / rho) sign(dp)   for dp < P_M,   0 once the reed is shut (dp >= P_M)
// with dp = p_mouth - p (p the pressure inside the mouthpiece), A = w h0 the channel's open area at rest
// and P_M the pressure that closes it. Attach it to a pipe's input (pipes::input_modal_model), whose
// "velocity" is pressure and whose "force" is flow. The flow first rises with dp, then falls as the reed
// closes: that falling branch is a negative resistance, and once it beats the pipe's losses at a
// resonance the column starts to sound (for a lossless pipe at blowing pressure P_M / 3).
// Like the bow, the flow equation is solved implicitly, keeping the root nearest the previous one.
class Reed : public Exciter {
public:
	Reed(Site s, double mouth_pressure, double closing_pressure, double open_area, double rho = 1.2);
	void set_pressure(double pm) { p_m = pm; }
	double force(double t, double dt, double free_y, double free_v, double gain_y, double gain_v) override;
	bool feels_residual_rate() const override { return true; }
	double flow() const { return U; }
	double flow_of(double dp) const;  // the flow law above [m^3/s]
private:
	double p_m, P_M, A, rho;
	double last_dp = 0.0, U = 0.0;
};

enum class Measure { Displacement, Velocity };

class Instrument {
public:
	explicit Instrument(double sample_rate);

	double sample_rate() const { return fs; }
	double dt() const { return 1.0 / fs; }
	double time() const { return t; }

	// ---- Parts and points
	std::size_t add_part(ModalModel model);
	std::size_t parts() const { return banks.size(); }
	ModalBank& part(std::size_t i) { return banks.at(i); }
	// Change a part's pitch while it sounds (ModalBank::set_frequency_scale), keeping the exciters,
	// joints and microphones on it consistent. Joint forces carry over (a retune is not a restart), and
	// the microphones' per-mode gains are recomputed once the pitch has moved by mic_retune_tolerance.
	void retune(std::size_t part, double scale);
	static constexpr double mic_retune_tolerance = 0.005;  // fractional pitch change, ~9 cents
	const ModalBank& part(std::size_t i) const { return banks.at(i); }
	Site at(std::size_t part, const Point& p);  // registers p (or finds it, if already registered)

	// ---- Joining parts
	// Rigid: the two points move together. Spring-damper: force K (y_a - y_b) + R (v_a - v_b),
	// pulling b toward a and a toward b. Points may be on the same part. Throws std::out_of_range if
	// either Site names no part or point of this instrument.
	void connect(Site a, Site b);
	void connect(Site a, Site b, double stiffness, double damping);

	// ---- Excitation
	// The returned reference stays valid for the instrument's lifetime: an exciter that has finished stops
	// acting but is kept, so a player may go on adjusting it (a bow whose stroke has ended, say).
	template<class E, class... Args>
	E& add(Args&&... args) {
		auto e = std::make_unique<E>(std::forward<Args>(args)...);
		E& ref = *e;
		attach(std::move(e));
		return ref;
	}
	// Hold the point at `height` [m] and let go: the instrument starts from the static shape under a
	// point force there, with no velocity (ModalBank::pluck). On a part with joints the WHOLE joined
	// system takes that shape: the joint forces are solved statically together with the pluck force, so
	// joined points start together and the joints start out carrying the force that holds them. height
	// is then the point's true displacement (kept modes plus the left-out modes' residual flexibility).
	void pluck(Site s, double height);
	void strike(Site s, double impulse); // instant impulse [N s]
	std::size_t exciters() const { return active.size(); }  // the ones still acting

	// ---- Listening
	// Each pickup reads displacement [m] or velocity [m/s] at a site, times gain, into a channel;
	// pickups on the same channel add up.
	std::size_t add_pickup(Site s, Measure what = Measure::Displacement, double gain = 1.0, std::size_t channel = 0);
	// Sound: give a part a radiator (how each of its modes sounds in the room), then place microphones.
	// A microphone hears every part that has a radiator, each with its own travel time; its output is in
	// volts (sensitivity x pressure-like signal), with self-noise added and clipping at max SPL.
	// How it works: each mode is a decaying sinusoid, so its sound at the microphone is the mode's velocity
	// times one complex number (amplitude and phase at the mode's frequency, which includes the pattern,
	// the proximity effect and the diaphragm). The part's whole travel time, rounded to samples, is a
	// delay line; only the remaining phase goes in the complex number.
	void set_radiator(std::size_t part, std::shared_ptr<const acoustics::Radiator> r);
	std::size_t add_microphone(const acoustics::Microphone& mic, std::size_t channel = 0, Air air = {});
	std::size_t channels() const { return out.size(); }
	double output(std::size_t channel = 0) const { return out.at(channel); }

	// ---- Running
	void step();
	std::vector<std::vector<float>> render(std::size_t samples);  // [channel][sample]
	double energy() const;  // in every part and spring connection [J]

private:
	struct Joint { Site a, b; double K, R; bool rigid; };
	struct Pickup { Site s; Measure what; double gain; std::size_t channel; };
	// gr: the residual flexibility at the exciter's point; last, last2: its forces on the two previous steps
	struct Active { std::unique_ptr<Exciter> e; double gy, gv, gr = 0.0, last = 0.0, last2 = 0.0; };
	// gr, gi: per-mode complex gain, computed at the part's frequency scale `scale`
	struct Hearing { std::size_t part; std::vector<double> gr, gi; std::vector<double> line; std::size_t pos = 0; double scale = 1.0; };
	struct Mic {
		acoustics::Microphone spec; std::size_t channel; Air air;
		std::vector<Hearing> hears; std::mt19937 rng; std::normal_distribution<double> noise{ 0.0, 1.0 };
	};
	void build_microphones();
	void hearing_gains(const Mic& m, Hearing& hr) const;
	void check_site(const Site& s, const char* who) const;
	double compliance(const Site& i, const Site& j) const;
	void pluck_joined(Site s, double height);

	void attach(std::unique_ptr<Exciter> e);
	double gain(const Site& i, const Site& j, bool velocity) const;
	double residual(const Site& i, const Site& j) const;
	void build_joint_solver();

	double fs, t = 0.0;
	std::vector<ModalBank> banks;
	std::vector<Joint> joints;
	std::vector<Pickup> pickups;
	std::vector<Active> active;
	std::vector<std::unique_ptr<Exciter>> retired;  // finished exciters, kept alive (see add)
	std::vector<double> out;
	std::vector<std::shared_ptr<const acoustics::Radiator>> radiators;
	std::vector<Mic> mics;
	bool mics_dirty = false;
	linalg::Matrix joint_inverse;
	linalg::Matrix joint_P, joint_Dres;
	linalg::Vector joint_force;  // joint forces at the current instant (F_k in the trapezoidal step)
	bool joints_dirty = false;
};

} // namespace audphys
