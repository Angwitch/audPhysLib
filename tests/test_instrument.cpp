#include "check.hpp"
#include "audphys/fourier.hpp"
#include "audphys/instrument.hpp"
#include "audphys/oscillators.hpp"
#include "audphys/strings.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

using namespace audphys;
static const double PI = std::numbers::pi;

// Frequencies [rad/s] of the strongest spectral peaks of y, highest first (Hann window, 8x padding,
// parabolic interpolation, peaks must be maxima over +-W bins)
static std::vector<double> peaks(std::vector<double> y, double fs, std::size_t count) {
	const std::size_t n = y.size();
	const auto win = fourier::window(fourier::Window::Hann, n);
	for (std::size_t k = 0; k < n; ++k) y[k] *= win[k];
	y.resize(8 * n, 0.0);
	const auto Y = fourier::rfft(y);
	std::vector<double> mag(Y.size());
	for (std::size_t k = 0; k < Y.size(); ++k) mag[k] = std::log(std::abs(Y[k]) + 1e-300);
	std::vector<std::pair<double, double>> found;  // (level, omega)
	const std::size_t W = 48;
	for (std::size_t k = W; k + W < mag.size(); ++k) {
		bool top = true;
		for (std::size_t j = k - W; j <= k + W && top; ++j) if (mag[j] > mag[k]) top = false;
		if (!top) continue;
		const double a = mag[k - 1], b = mag[k], c = mag[k + 1];
		const double kk = double(k) + 0.5 * (a - c) / (a - 2 * b + c);
		found.emplace_back(b, 2.0 * PI * kk * fs / double(y.size()));
	}
	std::sort(found.rbegin(), found.rend());
	std::vector<double> w;
	for (std::size_t i = 0; i < std::min(count, found.size()); ++i) w.push_back(found[i].second);
	std::sort(w.begin(), w.end());
	return w;
}

// The spectral peak nearest w_expected (within 2%)
static double peak_near(const std::vector<float>& yf, double fs, double w_expected) {
	const auto w = peaks(std::vector<double>(yf.begin(), yf.end()), fs, 40);
	double best = 0.0;
	for (double x : w) if (std::abs(x - w_expected) < std::abs(best - w_expected)) best = x;
	return std::abs(best - w_expected) < 0.02 * w_expected ? best : 0.0;
}

TEST(spring_joined_oscillators_have_textbook_normal_modes) {
	// Two masses m on springs K, joined by a spring Kc: normal modes sqrt(K/m) (in phase) and
	// sqrt((K + 2 Kc)/m) (opposite phase)
	const double m = 0.01, K = 4e4, Kc = 1.5e4, fs = 48000.0;
	Instrument inst(fs);
	const auto a = inst.add_part(oscillators::modal_model(oscillators::Oscillator(m, K)));
	const auto b = inst.add_part(oscillators::modal_model(oscillators::Oscillator(m, K)));
	const Site sa = inst.at(a, {}), sb = inst.at(b, {});
	inst.connect(sa, sb, Kc, 0.0);
	inst.add_pickup(sa);
	inst.strike(sa, 1e-3);
	const auto y = inst.render(std::size_t(fs));
	const auto w = peaks(std::vector<double>(y[0].begin(), y[0].end()), fs, 2);
	CHECK(w.size() == 2);
	CHECK_NEAR(w[0], std::sqrt(K / m), 1e-4);
	// The coupling force is second-order accurate in dt (the modes themselves are exact): 1e-4 at
	// 48 kHz for this mode, about 0.2 cents
	CHECK_NEAR(w[1], std::sqrt((K + 2 * Kc) / m), 2e-4);
}

TEST(rigidly_joined_strings_sound_as_one_string) {
	// Two strings, each fixed at its outer end and free at the inner end, joined rigidly at the free
	// ends: one fixed-fixed string of length L1 + L2, modes k pi c / (L1 + L2). Free-end modes alone
	// converge slowly at a joint (error ~ 1/N); the strings' residual flexibility removes that.
	const double fs = 96000.0, mu = 1e-3, T = 100.0, L1 = 0.3, L2 = 0.45;
	const double c = std::sqrt(T / mu);
	using strings::End;
	Instrument inst(fs);
	const auto s1 = inst.add_part(strings::modal_model(strings::String(L1, mu, T, 2e-4, { 2e11, 1.0 }), strings::Air(1e-6, 1.5e-5), 2 * PI * 30000, End::Fixed, End::Free));
	const auto s2 = inst.add_part(strings::modal_model(strings::String(L2, mu, T, 2e-4, { 2e11, 1.0 }), strings::Air(1e-6, 1.5e-5), 2 * PI * 30000, End::Free, End::Fixed));
	inst.connect(inst.at(s1, { L1 }), inst.at(s2, { 0.0 }));
	inst.add_pickup(inst.at(s1, { 0.11 }));
	inst.strike(inst.at(s1, { 0.07 }), 1e-4);
	const auto y = inst.render(std::size_t(fs));
	for (int k = 1; k <= 4; ++k) CHECK_NEAR(peak_near(y[0], fs, k * PI * c / (L1 + L2)), k * PI * c / (L1 + L2), 2e-5);
}

TEST(lossless_joined_system_conserves_energy) {
	const double fs = 48000.0;
	using strings::End;
	Instrument inst(fs);
	auto lossless = [](double L) {
		auto m = strings::modal_model(strings::String(L, 1e-3, 100.0, 2e-4, { 2e11, 1.0 }), strings::Air(), 2 * PI * 8000, End::Fixed, End::Free);
		m.set_loss_factor(0.0);
		return m;
	};
	const auto s1 = inst.add_part(lossless(0.3));
	const auto s2 = inst.add_part(lossless(0.4));
	const auto body = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.02, 3e5)));
	inst.connect(inst.at(s1, { 0.3 }), inst.at(body, {}));           // rigid
	inst.connect(inst.at(s2, { 0.4 }), inst.at(body, {}), 2e5, 0.0);  // spring
	inst.strike(inst.at(s1, { 0.1 }), 1e-4);
	const double E0 = inst.energy();
	double lo = E0, hi = E0;
	for (int k = 0; k < 48000; ++k) {
		inst.step();
		lo = std::min(lo, inst.energy());
		hi = std::max(hi, inst.energy());
	}
	// Both joint kinds hold energy to rounding error (~1e-12 measured): the rigid joint's force does
	// no net work, and the spring's trapezoidal force is symmetric in time
	CHECK_ABS((hi - lo) / E0, 0.0, 1e-9);
}

TEST(mallet_delivers_its_impulse) {
	// A heavy, soft oscillator barely moves during a 1 ms pulse: its momentum afterwards is J
	const double m = 2.0, J = 0.05;
	Instrument inst(48000.0);
	const auto p = inst.add_part(oscillators::modal_model(oscillators::Oscillator(m, 1.0)));
	const Site s = inst.at(p, {});
	inst.add<Mallet>(s, 0.0, J, 1e-3);
	for (int k = 0; k < 96; ++k) inst.step();
	CHECK_NEAR(m * inst.part(p).velocity(s.point), J, 1e-3);
	CHECK(inst.exciters() == 0);  // finished and dropped
}

TEST(hammer_bounces_off_and_excites_the_string) {
	const double fs = 96000.0;
	Instrument inst(fs);
	const auto s = inst.add_part(strings::modal_model(strings::String(0.65, 6e-3, 700.0, 5e-4, { 2e11, 4e7 }), strings::Air(), 2 * PI * 20000));
	const Site hit = inst.at(s, { 0.08 });
	auto& h = inst.add<Hammer>(hit, 0.008, 1e9, 2.5, 3.0);
	inst.add_pickup(hit);
	int contact = 0;
	for (int k = 0; k < int(0.02 * fs); ++k) {
		inst.step();
		if (inst.exciters() && h.speed() < 3.0 && h.position() > inst.output() - 1e-12) ++contact;
	}
	CHECK(inst.exciters() == 0 || h.speed() < 0.0);     // the hammer has turned back
	CHECK(contact > 10 && contact < int(0.01 * fs));      // contact lasts more than a few samples, less than 10 ms
	CHECK(inst.part(s).energy() > 0.0);
}

TEST(bowed_string_shows_helmholtz_motion) {
	// Bowed at beta = 1/9 of its length with a playable force, a string sticks to the bow for a
	// fraction 1 - beta of each period and slips once, and sounds at its fundamental c / 2L.
	// (Pressed much harder, a lightly damped string slips several times a period: Schelleng's
	// "raucous" region, above the maximum bow force.)
	const double fs = 48000.0, L = 0.33;
	const strings::String str(L, 6e-4, 60.0, 3e-4, { 2e11, 4e7 });
	Instrument inst(fs);
	const auto s = inst.add_part(strings::modal_model(str, strings::Air(), 2 * PI * 12000));
	auto& bow = inst.add<Bow>(inst.at(s, { L / 9.0 }), 0.1, 0.05);
	inst.add_pickup(inst.at(s, { L / 2.0 }), Measure::Velocity);
	int slips = 0, stuck = 0;
	bool was = true;
	std::vector<float> y;
	for (int k = 0; k < int(fs); ++k) {
		inst.step();
		if (k >= int(0.5 * fs)) {
			y.push_back(float(inst.output()));
			if (!bow.sticking() && was) ++slips;
			stuck += bow.sticking();
		}
		was = bow.sticking();
	}
	const double f0 = str.wavespeed() / (2 * L);
	CHECK_NEAR(slips / (0.5 * f0), 1.0, 0.02);
	CHECK_NEAR(stuck / (0.5 * fs), 1.0 - 1.0 / 9.0, 0.03);
	CHECK_NEAR(peak_near(y, fs, 2 * PI * f0), 2 * PI * f0, 5e-3);
}

TEST(finished_exciter_stays_valid_and_silent) {
	// add() returns a reference the player may keep using after the exciter's time is over (a violin
	// part sets the bow's speed every sample, past the end of the stroke): it must stay a live object,
	// and setting it must no longer move the string.
	const double fs = 48000.0, L = 0.33;
	const strings::String str(L, 6e-4, 60.0, 3e-4, { 2e11, 4e7 });
	Instrument inst(fs);
	const auto s = inst.add_part(strings::modal_model(str, strings::Air(), 2 * PI * 12000));
	auto& bow = inst.add<Bow>(inst.at(s, { L / 9.0 }), 0.1, 0.05, 0.8, 0.3, 0.1, 0.0, 0.1);  // stroke ends at 0.1 s
	inst.add_pickup(inst.at(s, { L / 2.0 }), Measure::Velocity);
	for (int k = 0; k < int(0.2 * fs); ++k) inst.step();
	CHECK(inst.exciters() == 0);
	double before = 0.0, after = 0.0;
	for (int k = 0; k < int(0.05 * fs); ++k) { inst.step(); before = std::max(before, std::abs(inst.output())); }
	bow.set_speed(10.0);  // a live object: no effect on the string any more
	bow.set_force(10.0);
	for (int k = 0; k < int(0.05 * fs); ++k) { inst.step(); after = std::max(after, std::abs(inst.output())); }
	CHECK(after <= before * 1.0001);
}

TEST(bowed_string_follows_a_retune) {
	// A finger sliding up a semitone while the string is bowed: Instrument::retune scales the string's
	// modes and the bow's cached gains, and the Helmholtz motion moves to the new pitch.
	const double fs = 48000.0, L = 0.33;
	const strings::String str(L, 6e-4, 60.0, 3e-4, { 2e11, 4e7 });
	Instrument inst(fs);
	const auto s = inst.add_part(strings::modal_model(str, strings::Air(), 2 * PI * 12000));
	inst.add<Bow>(inst.at(s, { L / 9.0 }), 0.1, 0.05);
	inst.add_pickup(inst.at(s, { L / 2.0 }), Measure::Velocity);
	const double semitone = std::pow(2.0, 1.0 / 12.0);
	std::vector<float> y;
	for (int k = 0; k < int(1.2 * fs); ++k) {
		const double t = k / fs;
		if (t > 0.3 && t < 0.4) inst.retune(s, 1.0 + (semitone - 1.0) * (t - 0.3) / 0.1);  // 100 ms slide
		if (t >= 0.4) inst.retune(s, semitone);
		inst.step();
		if (t >= 0.7) y.push_back(float(inst.output()));
	}
	const double f1 = semitone * str.wavespeed() / (2 * L);
	CHECK_NEAR(peak_near(y, fs, 2 * PI * f1), 2 * PI * f1, 5e-3);
}

// ---- Code review, step 7: regression tests for the fixed bugs and risks ----------------------------

// Bug: pluck() used to put only the plucked part into its own static shape. The string's Free end,
// joined to the body, then started 2 mm away from it and the joint snapped it back within three
// samples (a click). Now the joined system is plucked as a whole: the joined end starts where the joint
// holds it and stays there until the pluck's wave arrives (~1.2 ms, 58 samples, here), and the
// lossless system's energy is constant from the first instant, which also checks that the joints
// start out carrying the right force.
TEST(instrument_pluck_of_a_joined_part_starts_in_equilibrium) {
	using namespace strings;
	const double L = 0.65, r = 2e-4, mu = 7800.0 * PI * r * r, h = 2e-3;
	auto sm = modal_model(String(L, mu, 72.0, r, { 2e11, 1.0 }), Air(), 2 * PI * 8000, End::Fixed, End::Free);
	sm.set_loss_factor(0.0);
	Instrument inst(48000.0);
	const auto str = inst.add_part(sm);
	const auto body = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.1, 4e5)));
	const Site end = inst.at(str, { L });
	inst.connect(end, inst.at(body, {}));
	inst.pluck(inst.at(str, { 0.5 * L }), h);
	const double y0 = inst.part(str).displacement(end.point), E0 = inst.energy();
	CHECK(std::abs(y0) < 0.05 * h);  // was 2.0 mm = h: the end lifted with the pluck
	double moved = 0.0;
	for (int k = 0; k < 20; ++k) {
		inst.step();
		moved = std::max(moved, std::abs(inst.part(str).displacement(end.point) - y0));
	}
	CHECK(moved < 1e-3 * h);  // measured 0.015% of h; was 144% (the snap)
	double lo = E0, hi = E0;
	for (int k = 0; k < 48000; ++k) {
		inst.step();
		lo = std::min(lo, inst.energy());
		hi = std::max(hi, inst.energy());
	}
	CHECK_ABS((hi - lo) / E0, 0.0, 1e-9);  // measured ~5e-12; was 75 (the snap's work)
}

// A part with no joints is plucked exactly as before: to the requested height in its kept modes
TEST(instrument_pluck_of_a_free_part_is_unchanged) {
	Instrument inst(48000.0);
	const auto p = inst.add_part(strings::modal_model(strings::String(0.65, 1e-3, 100.0, 2e-4, { 2e11, 2e8 }), strings::Air(), 2 * PI * 8000));
	const Site s = inst.at(p, { 0.2 });
	inst.pluck(s, 1e-3);
	CHECK_NEAR(inst.part(p).displacement(s.point), 1e-3, 1e-12);
}

// Risk: a retune of a joined part rebuilds the joint solver, and the rebuild used to zero the joint
// forces F_k that the trapezoidal step averages with. A lossless pair retuned by a trillionth every 32
// samples (no physical change at all) lost 45% of its energy in a second.
TEST(instrument_retune_of_a_joined_part_keeps_its_energy) {
	Instrument inst(48000.0);
	const auto a = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.01, 4e4)));
	const auto b = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.02, 9e4)));
	inst.connect(inst.at(a, {}), inst.at(b, {}), 5e4, 0.0);
	inst.strike(inst.at(a, {}), 1e-3);
	inst.step();
	const double E0 = inst.energy();
	for (int k = 1; k < 48000; ++k) {
		if (k % 32 == 0) inst.retune(a, (k / 32) % 2 ? 1.0 + 1e-12 : 1.0);
		inst.step();
	}
	CHECK_NEAR(inst.energy(), E0, 1e-9);
}

// Bug: microphones heard each mode at the frequency it was built with, even after a retune. A part
// retuned by 2 must now sound at the microphone exactly like the same part built at twice the
// frequency (same states, same radiator, same microphone). The retune happens after the microphones
// are built, so this exercises the refresh in retune(), not just the first build.
TEST(instrument_microphone_follows_a_retune) {
	auto run = [](double K, bool retune_to_2) {
		Instrument inst(48000.0);
		const auto p = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.01, K, 0.2)));
		inst.set_radiator(p, std::make_shared<acoustics::PointSource>(
			1, [](std::size_t, double) { return acoustics::Complex(1e-4, 0.0); }, Point{ 0, 0, 0 }));
		acoustics::Microphone mic;
		mic.position = { 1.0, 0.0, 0.0 };
		mic.self_noise_dba = -200.0;
		inst.add_microphone(mic);
		inst.step();                       // builds the microphones, at the part's built pitch
		if (retune_to_2) inst.retune(p, 2.0);
		inst.strike(inst.at(p, {}), 1e-4);
		return inst.render(2000)[0];
	};
	const auto retuned = run(4e4, true), built = run(4.0 * 4e4, false);  // K x 4 = frequency x 2
	double peak = 0.0, diff = 0.0;
	for (std::size_t k = 0; k < built.size(); ++k) {
		peak = std::max(peak, double(std::abs(built[k])));
		diff = std::max(diff, double(std::abs(retuned[k] - built[k])));
	}
	CHECK(peak > 0.0);
	CHECK(diff <= 1e-6 * peak);  // float output: equal to its precision
}

// Risk: connect() stored Sites unchecked and step() indexed parts without bounds checks (undefined
// behaviour). Every entry that takes a Site now refuses one that names no part or point.
TEST(instrument_rejects_unknown_sites) {
	Instrument inst(48000.0);
	const auto p = inst.add_part(oscillators::modal_model(oscillators::Oscillator(0.01, 4e4)));
	const Site good = inst.at(p, {});
	CHECK_THROWS(inst.connect(good, Site{ 5, 0 }));            // no part 5
	CHECK_THROWS(inst.connect(good, Site{ p, 7 }, 1e3, 0.0));  // part p has no point 7
	CHECK_THROWS(inst.add_pickup(Site{ p, 7 }));
	CHECK_THROWS(inst.pluck(Site{ 5, 0 }, 1e-3));
	CHECK_THROWS(inst.strike(Site{ p, 7 }, 1e-3));
	CHECK_THROWS(inst.add<Mallet>(Site{ 5, 0 }, 0.0, 1e-3, 1e-3));
}

// ---- Contacts, loose masses, dashpots and what microphones hear of a push ----

static ModalModel free_mass(double m, double soft_hz = 0.5) {  // a mass on a spring too soft to matter here
	const double w = 2.0 * std::numbers::pi * soft_hz;
	return ModalModel({ w }, { 0.0 }, { m }, [](std::size_t, const Point&) { return 1.0; });
}

// Two masses collide through a lossless contact: momentum is kept exactly, energy returns, and equal masses swap speeds
TEST(instrument_contact_collision) {
	Instrument ins(48000.0);
	const auto a = ins.add_part(free_mass(0.1)), b = ins.add_part(free_mass(0.1));
	const Site A = ins.at(a, {}), B = ins.at(b, {});
	const auto c = ins.add_contact(A, B, 1e5, 0.0, 1e-3);  // a above b, 1 mm away
	ins.strike(B, 0.1);  // b rises at 1 m/s
	double most = 0.0;
	for (int k = 0; k < 480; ++k) { ins.step(); most = std::max(most, ins.contact_force(c)); }
	CHECK(most > 10.0);
	CHECK(ins.contact_force(c) == 0.0);
	CHECK_NEAR(ins.part(a).velocity(0), 1.0, 0.02);
	CHECK(std::abs(ins.part(b).velocity(0)) < 0.02);
	CHECK_NEAR(ins.part(a).velocity(0) + ins.part(b).velocity(0), 1.0, 2e-3);
}

// Surfaces pressed together at rest stay at rest, and never pull once they part
TEST(instrument_contact_rest_and_release) {
	Instrument ins(48000.0);
	const auto a = ins.add_part(oscillators::modal_model(oscillators::Oscillator(0.1, 1e4, 1.0))), b = ins.add_part(oscillators::modal_model(oscillators::Oscillator(0.2, 2e4, 1.0)));
	const auto c = ins.add_contact(ins.at(a, {}), ins.at(b, {}), 1e5, 5.0, -1e-4);
	for (int k = 0; k < 100; ++k) ins.step();
	CHECK_NEAR(ins.contact_force(c), 10.0, 1e-12);  // K |gap|
	CHECK(std::abs(ins.part(a).displacement(0)) < 1e-15 && std::abs(ins.part(b).displacement(0)) < 1e-15);  // rounding only
	ins.set_gap(c, 1.0);  // taken apart: only the steady push goes
	ins.step();
	CHECK(ins.contact_force(c) == 0.0);
	CHECK(ins.part(a).velocity(0) < 0.0 && ins.part(b).velocity(0) > 0.0);  // each springs back toward the other
	CHECK_THROWS(ins.add_contact(Site{ 9, 0 }, ins.at(b, {}), 1e5, 0.0));
	CHECK_THROWS(ins.set_gap(3, 0.0));
}

// A loose mass resting on a still part does nothing. Once the part jumps away from it they part and slap back
// together, without making energy, and the motion dies away
TEST(instrument_rattle) {
	Instrument ins(48000.0);
	const auto p = ins.add_part(oscillators::modal_model(oscillators::Oscillator(0.01, 1.6e4, 0.2)));
	const Site s = ins.at(p, {});
	const Rattle& r = ins.add<Rattle>(s, 1e-3, 0.5);
	for (int k = 0; k < 100; ++k) ins.step();
	CHECK(ins.energy() < 1e-28);  // rounding only
	ins.strike(s, -5e-3);  // the part pushes the mass off at 0.5 m/s, then swings back away from it
	int apart = 0, slaps = 0;
	double before = 1.0, most = 0.0;
	const double E0 = ins.energy();
	for (int k = 0; k < 48000; ++k) {
		ins.step();
		most = std::max(most, ins.energy());
		const bool off = r.contact_force() == 0.5;  // no contact: only the missing preload
		apart += off;
		slaps += !off && before == 0.5;
		before = r.contact_force();
	}
	CHECK(apart > 50 && slaps >= 3);
	CHECK(most < 1.05 * E0 + 1e-4);  // (the preload's own work is about 0.5 N x the travel)
	CHECK(ins.energy() < 1e-3 * E0);
}

// A dashpot R on a mass m adds R / 2m to the decay rate
TEST(instrument_damper) {
	Instrument ins(48000.0);
	const auto p = ins.add_part(oscillators::modal_model(oscillators::Oscillator(0.05, 5e4, 0.0)));
	const Site s = ins.at(p, {});
	ins.add<Damper>(s, 1.0);
	ins.strike(s, 0.01);
	const double E0 = ins.energy();
	for (int k = 0; k < 4800; ++k) ins.step();
	CHECK_NEAR(std::log(E0 / ins.energy()) / 0.2, 1.0 / (2.0 * 0.05), 0.02);
	CHECK_THROWS(ins.add<Damper>(s, -1.0));
}

// A steady push bends a part and then makes no sound. The free-motion formula hears it as a steady pressure;
// Microphone::hears_pushes does not. A negative sensitivity turns the polarity.
TEST(instrument_microphone_hears_pushes) {
	struct Lean : Exciter { using Exciter::Exciter; double force(double, double, double, double, double, double) override { return 1.0; } };
	auto last = [](bool pushes, double sensitivity) {
		Instrument ins(48000.0);
		const auto p = ins.add_part(oscillators::modal_model(oscillators::Oscillator(0.01, 4e4, 8.0)));
		ins.set_radiator(p, std::make_shared<acoustics::PointSource>(1, [](std::size_t, double) { return acoustics::Complex(1e-2, 0.0); }, Point{}));
		acoustics::Microphone mic;
		mic.position = { 0.3, 0.0, 0.0 };
		mic.self_noise_dba = -200.0;
		mic.sensitivity = sensitivity;
		mic.hears_pushes = pushes;
		ins.add_microphone(mic);
		ins.add<Lean>(ins.at(p, {}));
		return double(ins.render(24000)[0].back());
	};
	const double without = last(false, 1.0), with = last(true, 1.0);
	CHECK(std::abs(without) > 1e-4);
	CHECK(std::abs(with) < 1e-3 * std::abs(without));
	CHECK_NEAR(last(false, -1.0), -without, 1e-6);
}

// The threshold: a reed blown just below it dies away, just above it sounds
TEST(instrument_reed_threshold) {
	CHECK_NEAR(Reed::threshold(0.35, 1.0, 1e9), 1.0 / 3.0, 1e-6);  // without losses
	CHECK_THROWS(Reed::threshold(0.2, 1.0, 1.0));
	const double Z0 = 2e6, zeta = 0.35, PM = 6000.0, w = 2 * PI * 200.0, Q = 30.0, F = 2.0 * w * Z0 / PI;
	// one resonance of a cylinder: Z = F j w / (w0^2 - w^2 + j w w0 / Q), its height F Q / w0
	const double x = Reed::threshold(zeta, Z0, F * Q / w);
	auto late = [&](double pm) {
		Instrument ins(48000.0);
		const auto p = ins.add_part(ModalModel({ w }, { 0.5 * w / Q }, { 1.0 / F }, [](std::size_t, const Point&) { return 1.0; }));
		ins.add<Reed>(ins.at(p, {}), pm * PM, PM, Reed::open_area(zeta, Z0, PM));
		ins.strike(ins.at(p, {}), 20.0 / F);  // a small push: 20 Pa
		double top = 0.0;
		for (int k = 0; k < 72000; ++k) { ins.step(); if (k > 67000) top = std::max(top, std::abs(ins.part(p).velocity(0))); }
		return top;
	};
	CHECK(late(0.94 * x) < 1.0);
	CHECK(late(1.06 * x) > 200.0);
}
