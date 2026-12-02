#include "plates.hpp"
#include "export.hpp"
#include "tools.hpp"

#include <cmath>
namespace audphys::plate{

float Plate::long_wave_speed() {
	return std::sqrt((E*(1.0f-v))/(rho*(1.0f+v)*(1.0f-2.0f*v)));
}

float Plate::bending_wave_speed(float f) {
	return std::sqrt(1.8f * f * h * long_wave_speed());
}

float Plate::frequency(float k) { // k depends on the boundary conditions
	return 0.0459f * h * long_wave_speed() * k * k
}
}