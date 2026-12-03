// A clarinet-like instrument: a single reed on a cylindrical bore, heard by a microphone in front of
// the open end. Built from three library pieces:
//   pipes::Pipe + pipes::input_modal_model   the bore, seen from the mouthpiece (its impedance peaks as modes)
//   Reed                                     the reed valve (quasi-static flow law)
//   pipes::end_radiator + Microphone         the sound leaving the open end
//
// Bore: 0.57 m long, 7.5 mm radius (a B-flat clarinet's bore is ~7.3-7.5 mm; length chosen for D3,
// its lowest written note, ~147 Hz, without the bell). Reed: closing pressure 6 kPa and open area 9 mm^2
// (reed channel ~12 mm x 0.75 mm), typical values from the literature (e.g. Dalmont, Gilbert & Ollivier,
// JASA 2003). These give the dimensionless reed parameter zeta = Z0 A sqrt(2 / rho P_M) ~ 0.35.
//
// The player: blowing pressure rises in 40 ms to 2.6 kPa, swells to 4.2 kPa (crescendo), and falls
// back to 0 at the end. The oscillation threshold is printed: below it the bore stays silent.
//
// Writes clarinet_D3.wav: left = microphone 1 m away, right = pressure inside the mouthpiece

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;

int main() {
	const double PI = std::numbers::pi, RATE = 48000.0;
	const Air air;
	const pipes::Pipe bore(0.57, 0.0075, pipes::End::OpenUnflanged, air);
	const ModalModel model = pipes::input_modal_model(bore, 2.0 * PI * 8000.0);
	std::printf("bore resonances [Hz]:");
	for (std::size_t n = 0; n < 6; ++n) std::printf(" %.1f", model.omega(n) / (2 * PI));
	std::printf("   (odd multiples of the first, stretched slightly)\n");

	const double PM = 6000.0, A = 9e-6;
	const double zeta = bore.characteristic_impedance() * A * std::sqrt(2.0 / (air.get_rho() * PM));
	const double r = bore.characteristic_impedance() / (zeta * std::abs(bore.input_impedance(model.omega(0))));
	const double x = brent([r](double x) { return (3.0 * x - 1.0) / (2.0 * std::sqrt(x)) - r; }, 0.3, 1.0, 1e-14, std::size_t(100));
	std::printf("zeta = %.3f; the note starts above %.0f Pa blowing pressure\n", zeta, x * PM);

	Instrument cl(RATE);
	const auto p = cl.add_part(model);
	const Site mouthpiece = cl.at(p, {});
	auto& reed = cl.add<Reed>(mouthpiece, 0.0, PM, A, air.get_rho());
	cl.add_pickup(mouthpiece, Measure::Velocity, 1.0 / 6000.0, 1);  // mouthpiece pressure, scaled to ~1
	cl.set_radiator(p, pipes::end_radiator(bore, model, Point{ 0.0, 0.0, 0.0 }));
	acoustics::Microphone mic;
	mic.position = { 0.3, 0.0, 0.95 };  // ~1 m from the open end, a little off its axis
	cl.add_microphone(mic, 0, air);

	const double T = 3.0;
	const std::size_t N = std::size_t(T * RATE);
	std::vector<float> left(N), right(N);
	for (std::size_t k = 0; k < N; ++k) {
		const double t = double(k) / RATE;
		double pm = 2600.0 * std::min(1.0, t / 0.04);                       // attack
		pm += 1600.0 * std::clamp((t - 0.8) / 1.4, 0.0, 1.0);               // crescendo
		pm *= std::clamp((T - 0.05 - t) / 0.06, 0.0, 1.0);                  // release
		reed.set_pressure(pm);
		cl.step();
		left[k] = float(cl.output(0));
		right[k] = float(cl.output(1));
	}
	float peak = 0.0f;
	for (float v : left) peak = std::max(peak, std::fabs(v));
	std::printf("loudest pressure at the microphone: %.2f Pa (%.0f dB SPL peak)\n", peak / mic.sensitivity,
	            20.0 * std::log10(peak / mic.sensitivity / 20e-6));
	std::vector<std::vector<float>> both{ left, right };
	normalize(both[0]);
	normalize(both[1]);
	if (!write_stereo_wav("clarinet_D3.wav", int(RATE), 24, both[0], both[1])) return 1;
	std::printf("wrote clarinet_D3.wav\n");
}
