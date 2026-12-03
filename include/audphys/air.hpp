#pragma once
// Properties of the surrounding air, shared by every module.

namespace audphys {

class Air {
public:
	Air() = default;
	Air(double rho_, double eta_) : rho(rho_), eta(eta_) {}
	Air(double rho_, double eta_, double c_, double gamma_ = 1.4, double prandtl_ = 0.71)
		: rho(rho_), eta(eta_), c(c_), gamma(gamma_), prandtl(prandtl_) {}
	double get_rho() const { return rho; }
	double get_eta() const { return eta; }
	double get_c() const { return c; }
	double get_gamma() const { return gamma; }
	double get_prandtl() const { return prandtl; }
	double impedance() const { return rho * c; }  // characteristic impedance rho c [Pa s/m]
private:
	double rho = 1.2;      // density [kg/m^3]
	double eta = 1.5e-5;   // kinematic viscosity [m^2/s]
	double c = 343.0;      // speed of sound [m/s] (20 C)
	double gamma = 1.4;    // ratio of specific heats
	double prandtl = 0.71; // Prandtl number
};

} // namespace audphys
