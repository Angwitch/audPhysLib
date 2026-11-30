#pragma once
#include "input.hpp"

namespace audphys::membranes{
// Rectangular membrane with dimensions (Lx,Ly), constant surface tension T, and fixed rim
class RectangularMembrane{
public:
	float get_lx() const {return lx;};
	float get_ly() const {return ly;};
	float get_tension() const {return tension;};
	float get_sigma() const {return sigma;};

	float mode_frequencies(std::size_t m, std::size_t n); // w_mn = sqrt(T/sigma) * sqrt( (m^2/Lx^2)+(n^2/Ly^2) ), for Lx = Ly, account for degenerate
	float dispersion(std::size_t m, std::size_t n); // Asin(mpix / Lx) sin(npiy / Ly)(M sin(omega t)+Ncos(omega t)) for M,N constants determined by b.c
													// square membrane has degenerate modes, z(x,y,t) = (az_mn + bz_nm)cos(omega_mnt) where a^2+b^2=1


private:
	float lx;		// x length [m]
	float ly;		// y length [m]
	float tension;  // tension [N]
	float sigma;    // area density [kg/m^2]
}

class CircularMembrane{
public:
	float get_radius() const {return a;};
	float get_tension() const {return T;};
	float get_sigma() const {return sigma;};

	float mode_frequencies(std::size_t m); //Solutions are Bessel functions of order m
private:
	float a;		// radius [m]
	float tension;  // tension [N]
	float sigma; 	// area density [kg/m^2]

}

float bessel(float v, float z); // first kind bessel function, J_v(z) = (1/2)z sum_{k=0}^inf (-0.25z^2)^k/(k! gamma(v+k+1))
float neumann(float v, float z); // second kind bessel funciton, (J_v(z)cos(vpi)-J_{-v}(z))/(sin(vpi))
}