#pragma once
// Properties of the surrounding air, shared by every module.
#include <cmath>
#include <stdexcept>
namespace audphys {

class Air {
public:
	Air() = default;
	Air(double rho_, double eta_) : rho(rho_), eta(eta_) {
		if (!(rho > 0.0)) throw std::invalid_argument("rho cannot be zero");
	}
	Air(double rho_, double eta_, double c_, double gamma_ = 1.4, double prandtl_ = 0.71)
		: rho(rho_), eta(eta_), c(c_), gamma(gamma_), prandtl(prandtl_) {
			if (!(rho > 0.0) || !(c > 0.0)) throw std::invalid_argument("rho or c cannot be zero");
		}
	static Air at(double celsius, double pressure = 101325.0) {
		const double T = celsius + 273.15;  // kelvin
		if (!(T > 0.0) || !(pressure > 0.0)) throw std::invalid_argument("Air::at: need T above absolute zero, pressure > 0");
		constexpr double R_air = 287.05;    // dry air; other gases need their own (and their own gamma)
		Air a;
		a.c = std::sqrt(a.gamma * R_air * T);
		a.rho = pressure / (R_air * T);
		const double mu = 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);  // Sutherland
		a.eta = mu / a.rho;
		a.Pa = pressure;
		return a;
	}
	double get_rho() const { return rho; }
	double get_eta() const { return eta; }
	double get_c() const { return c; }
	double get_gamma() const { return gamma; }
	double get_prandtl() const { return prandtl; }
	double get_Pa() const { return Pa; }
	double impedance() const { return rho * c; }  // characteristic impedance rho c [Pa s/m]
private:
	double rho = 1.2;      // density [kg/m^3]
	double eta = 1.5e-5;   // kinematic viscosity [m^2/s]
	double c = 343.0;      // speed of sound [m/s] (20 C)
	double gamma = 1.4;    // ratio of specific heats
	double prandtl = 0.71; // Prandtl number
	double Pa = 101325.0;  // Pa at sea level
};

} // namespace audphys
