// A free steel disc struck with a hard mallet: a flat, gong-like plate.
//
// Disc: radius 15 cm, 2 mm steel (E = 200 GPa, rho = 7850 kg/m^3, Poisson 0.29), free edge, as if hung
// on a thread. Struck 60% of the way out (angle 0); listened to 30% out, at 1 rad.
// The modes come from the exact frequency equation (J and I Bessel functions with the free edge's
// moment and Kirchhoff shear conditions); verify_scipy.py checks them against Leissa's equations and by
// their Rayleigh quotient.
//
// Assumed, not measured: loss factor 1e-3, a 0.3 ms mallet contact.
//
// Writes plate_disc_free.wav

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;
using namespace audphys::plates;

int main() {
	const double RATE = 48000.0, PI = std::numbers::pi, a = 0.15;
	const CircularPlate disc(Plate(7850.0, 0.29, 200e9, 0.002), a, BoundaryCondition::Free);

	std::printf("lowest modes (m nodal diameters, n-th root):\n");
	for (auto [m, n] : { std::pair{ 2, 1 }, { 0, 1 }, { 3, 1 }, { 1, 1 }, { 4, 1 } })
		std::printf("  (%d,%d)  lambda %.4f   %8.2f Hz\n", m, n, disc.lambda(std::size_t(m), std::size_t(n)),
		            disc.frequency(std::size_t(m), std::size_t(n)) / (2 * PI));

	Instrument gong(RATE);
	const auto p = gong.add_part(modal_model(disc, 2 * PI * 10000.0, 1e-3));
	std::printf("%zu modes below 10 kHz (both partners of every m >= 1 pair)\n", gong.part(p).modes());
	gong.add<Mallet>(gong.at(p, { 0.6 * a, 0.0 }), 0.0, 0.02, 0.3e-3);
	gong.add_pickup(gong.at(p, { 0.3 * a * std::cos(1.0), 0.3 * a * std::sin(1.0) }), Measure::Velocity);
	auto y = gong.render(std::size_t(4.0 * RATE));
	normalize(y);
	write_mono_wav("plate_disc_free.wav", int(RATE), 24, y[0]);
	std::printf("wrote plate_disc_free.wav\n");
}
