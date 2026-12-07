#include "check.hpp"
#include "audphys/air.hpp"

#include <cmath>

using audphys::Air;

// Code review row 13: impossible air is refused where it is built, not far away as a division by zero
TEST(air_rejects_bad_input) {
	CHECK_THROWS(Air(0.0, 1.5e-5));
	CHECK_THROWS(Air(-1.2, 1.5e-5));
	CHECK_THROWS(Air(std::nan(""), 1.5e-5));
	CHECK_THROWS(Air(1.2, 1.5e-5, 0.0));
	CHECK_THROWS(Air(1.2, 1.5e-5, -343.0));
	CHECK_THROWS(Air::at(-300.0));          // below absolute zero
	CHECK_THROWS(Air::at(20.0, 0.0));       // no pressure
}

// Code review row 14: Air::at gives dry air whose properties agree with each other
TEST(air_at_temperature) {
	const Air a = Air::at(20.0);
	CHECK_NEAR(a.get_c(), 343.232, 1e-5);       // sqrt(gamma R T), T = 293.15 K
	CHECK_NEAR(a.get_rho(), 1.20412, 1e-5);     // P / (R T)
	CHECK_NEAR(a.get_eta(), 1.50593e-5, 1e-4);  // Sutherland viscosity / rho
	CHECK_NEAR(a.get_Pa(), 101325.0, 1e-15);
	// Ideal gas: c^2 = gamma P / rho at any temperature and pressure
	for (double celsius : { -20.0, 0.0, 20.0, 40.0 })
		for (double P : { 70000.0, 101325.0 }) {
			const Air b = Air::at(celsius, P);
			CHECK_NEAR(b.get_c() * b.get_c(), b.get_gamma() * b.get_Pa() / b.get_rho(), 1e-12);
		}
	// Warmer air: faster sound, lighter, more syrupy per unit mass
	const Air warm = Air::at(40.0);
	CHECK(warm.get_c() > a.get_c());
	CHECK(warm.get_rho() < a.get_rho());
	CHECK(warm.get_eta() > a.get_eta());
	// Speed of sound does not depend on pressure
	CHECK_NEAR(Air::at(20.0, 70000.0).get_c(), a.get_c(), 1e-15);
}
