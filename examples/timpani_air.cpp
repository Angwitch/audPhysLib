// The same 64 cm kettledrum as timpani_packer.cpp (Packer 1993: a = 0.32 m, 0.262 kg/m^2, 5360 N/m),
// now with the air around it and the kettle behind it, heard through two microphones.
//
//   head:   membranes::air_loaded_model, air on both faces, closed kettle of volume 1.2 pi a^3
//           (Packer's model kettle: a cylinder of depth 1.2 a; the real kettle's volume was not given)
//   sound:  acoustics::BaffledCircle (the head radiating above the rim, the drum body taken as a baffle)
//   mics:   two small-diaphragm omnis 0.8 m apart, 1.2 m above the head, pointing down
//
// Assumed: felt mallet with a 2.5 ms contact 8 cm in from the rim; internal loss factor of the
// head 1e-3 (the rest of the damping is the sound it radiates, computed).
//
// Writes timpani_air.wav (stereo)

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>

using namespace audphys;

int main() {
	const double PI = std::numbers::pi, a = 0.32, RATE = 48000.0;
	const Air air;
	const membranes::CircularMembrane head(a, 5360.0, 0.262);
	const double kettle = 1.2 * PI * a * a * a;
	const ModalModel model = membranes::air_loaded_model(head, air, 2.0 * PI * 3000.0, 1e-3, kettle, 2);

	// Name the lowest modes by their shape, and compare with Packer's measurements
	// Packer Table 7.1 (frequencies) and Table 7.2 (T60, the time for the sound to fall by 60 dB)
	struct Measured { std::size_t m, n; double f, t60; };
	const Measured packer[] = { { 0, 1, 140, 0.3 }, { 1, 1, 172, 0.8 }, { 2, 1, 258, 1.7 }, { 0, 2, 284, 0.4 },
	                            { 3, 1, 340, 2.7 }, { 1, 2, 344, 0.5 }, { 4, 1, 420, 1.7 }, { 0, 3, 467, 0.3 },
	                            { 2, 2, 493, 0.5 }, { 5, 1, 501, 2.6 } };
	auto find = [&](std::size_t m, std::size_t n) -> std::size_t {
		// the vacuum (m, n) mode has n - 1 nodal circles; count sign changes of the shape along the radius
		std::size_t seen = 0;
		for (std::size_t i = 0; i < model.count(); ++i) {
			const double t = PI / (4.0 * double(std::max<std::size_t>(m, 1)));  // away from nodal lines
			auto s = [&](double r) { return model.shape(i, { r * std::cos(t), r * std::sin(t), 0.0 }); };
			bool order_m = true;  // check the angular order: shape(theta) ~ cos(m theta)
			if (std::abs(s(0.5 * a)) < 1e-9) continue;
			for (std::size_t q = 0; q <= 6; ++q) if (q != m) {
				const double ang = PI / (4.0 * double(std::max<std::size_t>(q, 1)));
				const double r = 0.5 * a, base = s(r);
				const double ratio = model.shape(i, { r * std::cos(ang), r * std::sin(ang), 0.0 }) / base;
				const double want = std::cos(double(m) * ang) / std::cos(double(m) * t);
				if (std::abs(ratio - want) > 1e-6) { order_m = false; break; }
			}
			if (!order_m) continue;
			std::size_t changes = 0;
			for (int k = 1; k < 400; ++k) if (s(a * (k - 0.5) / 400.0) * s(a * (k + 0.5) / 400.0) < 0.0) ++changes;
			if (changes == n - 1 && ++seen == 1) return i;
		}
		return model.count();
	};
	const double f11 = model.omega(find(1, 1)) / (2.0 * PI);
	std::printf("mode   vacuum   in air   measured   ratio to (1,1): air  measured    T60 [s]: model  measured\n");
	for (const auto& p : packer) {
		const std::size_t i = find(p.m, p.n);
		const double f = model.omega(i) / (2.0 * PI);
		std::printf("(%zu,%zu) %8.1f %8.1f %10.0f %21.2f %9.2f %15.2f %9.1f%s\n", p.m, p.n, head.mode_frequencies(p.m, p.n) / (2 * PI), f,
		            p.f, f / f11, p.f / 172.0, std::log(1000.0) * model.decay_time(i), p.t60, (p.m == 0 && p.n != 2) ? " (<)" : "");
	}

	Instrument drum(RATE);
	const auto h = drum.add_part(model);
	drum.set_radiator(h, std::make_shared<acoustics::BaffledCircle>(model, a, Point{ 0.0, 0.0, 0.0 }, air));
	for (int side : { -1, 1 }) {
		acoustics::Microphone mic;
		mic.position = { 0.4 * side, 0.0, 1.2 };
		mic.axis = { 0.0, 0.0, -1.0 };
		mic.seed = unsigned(2 + side);
		drum.add_microphone(mic, side < 0 ? 0 : 1, air);
	}
	drum.add<Mallet>(drum.at(h, { 0.75 * a, 0.0 }), 0.0, 0.05, 2.5e-3);
	auto y = drum.render(std::size_t(5.0 * RATE));
	float peak = 0.0f;
	for (const auto& c : y) for (float v : c) peak = std::max(peak, std::fabs(v));
	std::printf("\n%zu modes up to 3 kHz; loudest pressure at the mics %.1f Pa (%.0f dB SPL peak)\n", model.count(),
	            peak / 0.012, 20.0 * std::log10(peak / 0.012 / 20e-6));
	const std::size_t fade = std::size_t(0.02 * RATE), n = y[0].size();
	for (auto& c : y) for (std::size_t k = 0; k < fade; ++k) c[n - 1 - k] *= float(k) / float(fade);
	normalize(y);
	if (!write_stereo_wav("timpani_air.wav", int(RATE), 24, y[0], y[1])) return 1;
	std::printf("wrote timpani_air.wav\n");
}
