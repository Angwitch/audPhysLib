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
	float long_wave_speed(float);
	float bending_wave_speed(float);
private:
	float rho;		// density [kg/m^3]
	float v; 		// poisson usually 0.3
	float E;		// young's mod
	float h; 		// thickness [m]
};

class CircularPlate{

};

}