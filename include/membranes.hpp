#pragma once
#include "input.hpp"
#include <cstddef>
#include <vector>
#include <string>

namespace audphys::membranes{
// Rectangular membrane with dimensions (Lx,Ly), constant surface tension T, and fixed rim
class RectangularMembrane{
public:
	RectangularMembrane(float lx, float ly, float tension, float sigma) : lx(lx), ly(ly), tension(tension), sigma(sigma) {};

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

// Table of the positive zeros j_mn of J_m, for 0 <= m <= max_m and 1 <= n <= max_n.
// j_mn is the n-th place where J_m crosses zero; a circular membrane mode (m,n) has
// m nodal diameters and n nodal circles (the rim counts as one).
class BesselZeroTable{
public:
	BesselZeroTable(std::size_t max_m, std::size_t max_n);

	std::size_t max_m() const {return M;};
	std::size_t max_n() const {return N;};
	bool contains(std::size_t m, std::size_t n) const {return m <= M && n >= 1 && n <= N;};
	float zero(std::size_t m, std::size_t n) const; // j_mn; throws std::out_of_range outside the table

	// Number of independent mode shapes sharing the frequency of mode (m,n), found by
	// searching the table for every (m',n') with |j_m'n' - j_mn| <= rel_tol * j_mn.
	// Each match counts 1 if m' = 0 (cos(0 theta) only) and 2 if m' >= 1 (cos and sin of m' theta).
	// Default tolerance sits between the table's float error (~1e-7) and the closest distinct pair
	// for m,n <= 30, j_16,2 vs j_20,1 (~5e-6 apart).
	std::size_t degeneracy(std::size_t m, std::size_t n, float rel_tol = 1e-6f) const;

private:
	std::size_t M, N;
	std::vector<float> z;	// row-major, (M+1) rows x N columns
};

std::vector<float> bessel_zeros(std::size_t m, std::size_t count); // first `count` positive zeros of J_m

// How a circular membrane is struck and listened to, for CircularMembrane::strike / write_wav
struct StrikeSettings{
	float r = 0.6f;				// strike point, radius as a fraction of a (0 = centre, 1 = rim); angle is 0
	float contact_time = 1e-3f;	// mallet contact time [s]: longer = softer mallet = darker sound
	float pickup_r = 0.4f;		// listening point, radius as a fraction of a
	float pickup_theta = 0.7f;	// listening point angle [rad]
	float duration = 3.0f;		// length of the recording [s]
};

// Circular membrane with radius a, constant surface tension T, and fixed rim
class CircularMembrane{
public:
	CircularMembrane(float a, float tension, float sigma) : a(a), tension(tension), sigma(sigma) {};

	float get_radius() const {return a;};
	float get_tension() const {return tension;};
	float get_sigma() const {return sigma;};

	// w_mn = (j_mn / a) sqrt(T/sigma), j_mn the n-th zero of J_m (n >= 1). NaN if n == 0
	float mode_frequencies(std::size_t m, std::size_t n);
	// Number of mode shapes vibrating at w_mn (1 for m = 0, 2 for m >= 1: cos and sin of m theta)
	std::size_t degeneracy(std::size_t m, std::size_t n) const;

	static const BesselZeroTable& zero_table(); // shared table, m <= 30, n <= 30

	// Modal synthesis of a mallet strike on the ideal (undamped) membrane: membrane velocity at the
	// pickup point, peak-normalised to 0.9. Modes ring at constant amplitude; only a 20 ms fade-out ends the file
	std::vector<float> strike(const StrikeSettings& s = {}, int sample_rate = 48000) const;
	// Renders strike(s) and saves it as a mono PCM .wav (bit_depth 16, 24 or 32). Returns false on failure
	bool write_wav(const std::string& file_name, const StrikeSettings& s = {}, int sample_rate = 48000, int bit_depth = 16) const;
private:
	float a;		// radius [m]
	float tension;  // tension [N]
	float sigma; 	// area density [kg/m^2]

};

float bessel(float v, float z); // first kind bessel function, J_v(z) = (z/2)^v sum_{k=0}^inf (-0.25z^2)^k/(k! gamma(v+k+1))
float neumann(float v, float z); // second kind bessel funciton, (J_v(z)cos(vpi)-J_{-v}(z))/(sin(vpi))
}