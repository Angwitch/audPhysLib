#include "export.hpp"
#include "tools.hpp"

namespace audphys::plate{
class Plate{
public:
	Plate(float rho_, float v_, float E_, float h_) : rho(rho_), v(v_), E(E_), h(h_){}
	Plate(Plate p) : rho(p.rho), v(p.v), E(p.E), h(p.h) {};  

	float get_rho() {return rho;};
	float get_poisson() {return v;};
	float get_youngs_mod() {return E;};
	float get_thickness() {return h;};

	float frequency();
	float long_wave_speed();
	float bending_wave_speed(float);
private:
	float rho;		// density [kg/m^3]
	float v; 		// poisson usually 0.3
	float E;		// young's mod
	float h; 		// thickness [m]
};

enum struct BoundaryCondition{Free, Fixed};

class CircularPlate{
public:
	CircularPlate(float a_, float v_, float E_, float h_, float p_, BoundaryCondition bc_) : a(a_), v(v_), E(E_), h(h_), p(p_),bc(bc_) {};
	CircularPlate(CircularPlate p) : a(p.a), v(p.v), E(p.E), h(p.h), p(p_), bc(p.bc) {};

	float get_radius() {return a;};
	float get_poisson() {return v;};
	float get_youngs_mod() {return E;};
	float get_thickness() {return h;};

	float wavenumber(int n, int m);
	float frequency(int n, int m);

private:
	float a; 	// radius [m]
	float v; 	// poisson 
	float E; 	// young's mod
	float h;	// thickness [m]
	float p;	// p =2 for flat, less than 2 otherwise (generally)
	BoundaryCondition bc;
};

class EllipiticalPlate{ // clamped plate with moderately small eccentricity
public:
	EllipiticalPlate(float a_, float b_, float h_, float E_, float rho_, float v_) : a(a_), b(b_), h(h_), E(E_), rho(rho_), v(v_) {};
	EllipiticalPlate(EllipiticalPlate p) : a(p.a), b(p.b), h(p.h), E(p.E), rho(p.rho), v(p.v) {};

	float get_major_axes() {return a;};
	float get_minor_axes() {return b;};
	float get_thickness() {return h;};
	float get_youngs_mod() {return E;};
	float get_density() {return rho;};
	float get_poisson() {return v;};

	float long_wave_speed();
	float frequency();
private:
	float a; 	// semimajor axes [m]
	float b;	// semiminor axes [m]
	float h; 	// thickness [m]
	float E;		// young's mod
	float rho;		// density [kg/m^3]
	float v; 		// poisson usually 0.3
};

}