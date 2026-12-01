#pragma once
#include "input.hpp"
#include <cstddef>

namespace audphys::membranes{
// Rectangular membrane with dimensions (Lx,Ly), constant surface tension T, and fixed rim
class RectangularMembrane{
public:
	RectangularMembrane(float lx_, float ly_, float t_, float sigma_) : lx(lx_), ly(ly_), tension(t_), sigma(sigma_) {};
	RectangularMembrane(RectangularMembrane m) : lx(m.lx), ly(m.ly), tension(m.tension), sigma(m.sigma) {};

	float get_lx() const {return lx;};
	float get_ly() const {return ly;};
	float get_tension() const {return tension;};
	float get_sigma() const {return sigma;};

	float mode_frequencies(std::size_t m, std::size_t n); // w_mn = sqrt(T/sigma) * sqrt( (m^2/Lx^2)+(n^2/Ly^2) ), for Lx = Ly, account for degenerate

	// z_mn(x,y,t) = A sin(m pi x / Lx) sin(n pi y / Ly) (M sin(omega t) + N cos(omega t)), omega = omega_mn
	// M, N are constants determined by the initial conditions
	float dispersion(std::size_t m, std::size_t n, float x, float y, float t, float A, float M, float N);
	// square membrane (Lx = Ly) has degenerate modes, z(x,y,t) = (a z_mn + b z_nm) cos(omega_mn t) where a^2+b^2=1
	// b is taken as sqrt(1 - a^2); returns NaN if Lx != Ly or |a| > 1
	float dispersion(std::size_t m, std::size_t n, float x, float y, float t, float a);

private:
	float lx;		// x length [m]
	float ly;		// y length [m]
	float tension;  // tension [N]
	float sigma;    // area density [kg/m^2]
};

class CircularMembrane{
public:
	CircularMembrane(float a_, float t_, float sigma_) : a(a_), tension(t_), sigma(sigma_) {};
	CircularMembrane(CircularMembrane m) : a(m.a), tension(m.tension), sigma(m.sigma) {};

	float get_radius() const {return a;};
	float get_tension() const {return tension;};
	float get_sigma() const {return sigma;};

	float mode_frequencies(std::size_t m); //Solutions are Bessel functions of order m
private:
	float a;		// radius [m]
	float tension;  // tension [N]
	float sigma; 	// area density [kg/m^2]

};

float bessel(float v, float z); // first kind bessel function, J_v(z) = (z/2)^v sum_{k=0}^inf (-0.25z^2)^k/(k! gamma(v+k+1))
float neumann(float v, float z); // second kind bessel funciton, (J_v(z)cos(vpi)-J_{-v}(z))/(sin(vpi))
}

/* AIRLOADING AND STIFFNESS 

*/