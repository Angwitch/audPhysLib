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
