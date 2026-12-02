#include "plates.hpp"
#include "export.hpp"
#include "tools.hpp"

#include <cmath>
#include <numbers>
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

float CircularPlate::wavenumber(int n, int m) {
	return (2.0 * n + m) * std::number::pi / (2.0 * a);
}

float CircularPlate::frequency(int n, int m) {
	return bending_wave_speed() * std::pow(c*(m+2.0f*n),p);
}

float EllipitcalPlate::long_wave_speed() {
	return std::sqrt((E*(1.0f-v))/(rho*(1.0f+v)*(1.0f-2.0f*v)));
}

float EllipitcalPlate::frequency() {
	return ((0.291 * long_wave_speed() * h) / (a*a)) * std::sqrt(1.f + (2.0f/3.0f) * (a/b)*(a/b) + std::pow(a/b,4));
}
}