// 64 cm orchestral kettledrum measured by T. A. Packer, "Acoustics of the orchestral kettledrum",
// MSc thesis, Durham University (1993).
//
// Measured specifications (Packer, Appendix B and Table 7.1):
//   head radius 0.32 m, Mylar 0.19 mm thick, surface density 0.262 kg/m^2, tension 5360 N/m
//   observed mode frequencies [Hz]: (0,1) 140, (1,1) 172, (2,1) 258, (0,2) 284, (3,1) 340,
//                                   (1,2) 344, (4,1) 420, (0,3) 467, (2,2) 493, (5,1) 501
//
// The membrane is still ideal: no air around it and no kettle behind it. This example shows how far
// that is from the real drum; timpani_air.cpp adds the air and the kettle and closes most of the gap.
//
// Assumed, not measured: felt mallet with a 2.5 ms contact, struck 8 cm in from the rim (r = 0.75 a),
// velocity pickup at r = 0.4 a, angle 0.7 rad; loss factor chosen so the (0,1) mode decays in 0.6 s.
//
// Writes timpani_packer_ideal.wav

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;
using namespace audphys::membranes;

int main() {
	const double a = 0.32, RATE = 48000.0;
	const CircularMembrane head(a, 5360.0, 0.262);

	struct Measured { std::size_t m, n; double f; };
	const Measured packer[] = { { 0, 1, 140 }, { 1, 1, 172 }, { 2, 1, 258 }, { 0, 2, 284 }, { 3, 1, 340 },
	                            { 1, 2, 344 }, { 4, 1, 420 }, { 0, 3, 467 }, { 2, 2, 493 }, { 5, 1, 501 } };
	const double f11 = head.mode_frequencies(1, 1) / (2 * std::numbers::pi);

	std::printf("mode   ideal [Hz]  measured [Hz]  ideal/measured   ratio to (1,1): ideal  measured\n");
	for (const auto& p : packer) {
		const double f = head.mode_frequencies(p.m, p.n) / (2 * std::numbers::pi);
		std::printf("(%zu,%zu) %10.1f %13.0f %15.2f %22.2f %9.2f\n", p.m, p.n, f, p.f, f / p.f, f / f11, p.f / 172.0);
	}
	std::printf("\nThe ideal membrane is ~1.5x too high and its overtones are inharmonic. Air loading lowers\n"
	            "every mode (most for the low ones), which is what pulls (1,1),(2,1),(3,1),(4,1) toward\n"
	            "1 : 1.5 : 2 : 2.5 -- the near-harmonic series that gives a real timpano its pitch.\n\n");

	// Loss factor eta with decay time 0.6 s for (0,1): a = eta w / 2 = 1 / 0.6
	const double w01 = head.mode_frequencies(0, 1);
	const double eta = 2.0 / (0.6 * w01);
	Instrument drum(RATE);
	const auto h = drum.add_part(modal_model(head, 2.0 * std::numbers::pi * 4000.0, eta));
	std::printf("%zu modes up to 4 kHz (both partners of every degenerate pair)\n", drum.part(h).modes());
	drum.add<Mallet>(drum.at(h, { 0.75 * a, 0.0 }), 0.0, 0.05, 2.5e-3);
	drum.add_pickup(drum.at(h, { 0.4 * a * std::cos(0.7), 0.4 * a * std::sin(0.7) }), Measure::Velocity);
	auto y = drum.render(std::size_t(4.0 * RATE));
	// 20 ms fade-out so the file does not end on a click
	const std::size_t fade = std::size_t(0.02 * RATE), n = y[0].size();
	for (std::size_t k = 0; k < fade; ++k) y[0][n - 1 - k] *= float(k) / float(fade);
	normalize(y);
	if (!write_mono_wav("timpani_packer_ideal.wav", int(RATE), 24, y[0])) return 1;
	std::printf("wrote timpani_packer_ideal.wav\n");
}
