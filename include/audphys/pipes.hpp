#pragma once
// ---- Pipes and resonators (Kinsler ch. 9-10) -------------------------------------------------------
//
// A cylindrical bore of length L and radius a carries plane waves. With characteristic impedance
// Z0 = rho c / S and acoustic impedance Z = p / U (U the volume velocity), a pipe terminated by Z_L has
// input impedance (transmission-line form)
//     Z_in = Z0 (Z_L cos kL + j Z0 sin kL) / (Z0 cos kL + j Z_L sin kL)
// and the flow leaving the far end is U_L / U_0 = 1 / (cos kL + j (Z_L / Z0) sin kL).
//
// Losses: viscous and thermal boundary layers at the wall attenuate and slightly slow the wave,
//     k = w / c + alpha (1 - j),   alpha = sqrt(w nu / 2) / (a c) (1 + (gamma - 1) / sqrt(Pr))
// (about 3e-5 sqrt(f) / a in air, Kinsler's wall attenuation), and the open end radiates:
//     unflanged (Levine & Schwinger, ka < ~1.5): Z_L = Z0 [ (ka)^2 / 4 + j 0.6133 ka ]
//     flanged (a piston in a baffle):           Z_L = Z0 [ R1(2ka) + j X1(2ka) ]
// The reactive part is the familiar end correction: the pipe sounds as if 0.61 a (or 0.82 a) longer.
//
// As a part, a pipe is seen from its input end: flow goes in, pressure comes back. The ModalModel's
// "force" is the volume flow U [m^3/s] into the input and its "velocity" is the pressure there [Pa].
// Each peak of Z_in becomes one mode,  Z_in ~ sum_n j w C_n / (w_n^2 - w^2 + 2 j a_n w),  fitted exactly
// at the peak (its frequency, height and half-power width).

#include <complex>
#include <cstddef>
#include <memory>
#include "acoustics.hpp"
#include "air.hpp"
#include "modal.hpp"

namespace audphys::pipes {

using Complex = std::complex<double>;

enum class End { Closed, OpenUnflanged, OpenFlanged };

class Pipe {
public:
	Pipe(double length, double radius, End far_end = End::OpenUnflanged, Air air = {});

	double get_length() const { return L; }
	double get_radius() const { return a; }
	End get_end() const { return end; }
	const Air& get_air() const { return air; }
	double area() const;
	double characteristic_impedance() const;     // Z0 = rho c / S [Pa s/m^3]
	double wall_attenuation(double w) const;     // alpha [Np/m]
	Complex wavenumber(double w) const;          // w/c + alpha (1 - j)
	double end_correction() const;               // 0.6133 a, 0.8216 a, or 0 for a closed end [m]
	Complex end_impedance(double w) const;       // Z_L [Pa s/m^3]; huge for a closed end
	Complex input_impedance(double w) const;     // Z_in [Pa s/m^3]
	Complex end_flow_ratio(double w) const;      // U(L) / U(0)

private:
	double L, a;
	End end;
	Air air;
};

// Every impedance peak up to omega_max, as modes (see above)
ModalModel input_modal_model(const Pipe& pipe, double omega_max);

// The sound of the pipe: its far end as a small source at `end_position` (in the world), emitting the
// end flow belonging to each mode's input pressure. A flanged end radiates into a half-space.
std::shared_ptr<acoustics::Radiator> end_radiator(const Pipe& pipe, const ModalModel& model, Point end_position);

} // namespace audphys::pipes
