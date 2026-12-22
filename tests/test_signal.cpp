#include "check.hpp"
#include "audphys/signal.hpp"

#include <cmath>
#include <numbers>
#include <vector>

using namespace audphys;
static const double PI = std::numbers::pi;
static const double RATE = 48000.0;

static std::vector<float> tone(double hz, double seconds, double second_partial = 0.0) {
	std::vector<float> y(std::size_t(seconds * RATE));
	for (std::size_t k = 0; k < y.size(); ++k) y[k] = float(std::sin(2 * PI * hz * double(k) / RATE) + second_partial * std::sin(4 * PI * hz * double(k) / RATE));
	return y;
}

TEST(signal_notes) {
	CHECK_NEAR(signal::note_omega(69), 2 * PI * 440.0, 1e-14);
	CHECK_NEAR(signal::note_omega(57), 2 * PI * 220.0, 1e-14);
	CHECK_NEAR(signal::note_omega(60), 2 * PI * 261.6255653005986, 1e-13);  // middle C
	CHECK_NEAR(signal::cents(signal::note_omega(60), signal::note_omega(67)), 700.0, 1e-12);
}

// Both ways of measuring a pitch find a known one, well inside a cent
TEST(signal_pitch) {
	for (double hz : { 58.27, 261.63, 1234.5 }) {
		const auto y = tone(hz, 1.0, 0.3);
		const double by_peak = signal::peak_omega(y, RATE, 2 * PI * hz * 1.01, 4800, 40000), by_count = signal::crossing_omega(y, RATE, 4800, 44800);
		CHECK(std::abs(signal::cents(2 * PI * hz, by_peak)) < 0.2);
		CHECK(std::abs(signal::cents(2 * PI * hz, by_count)) < 0.05);
	}
	CHECK(signal::crossing_omega(std::vector<float>(1000, 1.0f), RATE, 0, 1000) == 0.0);
	CHECK_THROWS(signal::peak_omega(tone(100, 0.1), RATE, 2 * PI * 100, 48000, 100));
}

// Two Butterworth sections: |H|^2 = 1 / (1 + r^4)^2 with r = tan(wc / 2 fs) / tan(w / 2 fs)
TEST(signal_highpass) {
	const double cut = 200.0;
	for (double hz : { 50.0, 200.0, 1000.0 }) {
		auto y = tone(hz, 1.0);
		signal::highpass(y, RATE, 2 * PI * cut);
		double e = 0.0;
		for (std::size_t k = 24000; k < 48000; ++k) e += double(y[k]) * y[k] / 24000.0;
		const double r = std::tan(PI * cut / RATE) / std::tan(PI * hz / RATE);
		CHECK_NEAR(std::sqrt(2.0 * e), 1.0 / (1.0 + std::pow(r, 4)), 2e-3);
	}
}

TEST(signal_fade) {
	std::vector<float> y(4800, 1.0f);
	signal::fade(y, RATE, 2400, 0.01);
	CHECK(y[2399] == 1.0f);
	CHECK_NEAR(double(y[2400 + 480]), std::exp(-1.0), 1e-6);
}
