#pragma once
// ---- Pipes and resonators (Kinsler ch. 9-10) -------------------------------------------------------
//
// Notation: time dependence e^{j w t} throughout (an outgoing wave is e^{j(w t - k x)}); S = pi a^2 the bore
// area; Z = p / U the acoustic impedance, U the volume velocity [m^3/s]; Z0 = rho c / S [Pa s/m^3].
//
// ---- 1. Plane waves in the bore
// A cylindrical bore of length L and radius a, terminated by Z_L, has input impedance
// (transmission-line form, Kinsler ch. 10)
//     Z_in = Z0 (Z_L cos kL + j Z0 sin kL) / (Z0 cos kL + j Z_L sin kL)
// which for a closed far end (Z_L -> infinity) is Z_in = -j Z0 cot kL. The flow leaving the far end is
//     U_L / U_0 = 1 / (cos kL + j (Z_L / Z0) sin kL).
//
// ---- 2. Wall losses
// Viscous and thermal boundary layers at the wall attenuate and slightly slow the wave:
//     k = w / c + alpha (1 - j),   alpha = sqrt(w nu / 2) / (a c) (1 + (gamma - 1) / sqrt(Pr))
// with nu the kinematic viscosity, gamma the ratio of specific heats and Pr the Prandtl number (Air);
// about 3e-5 sqrt(f) / a in air (Kinsler's wall attenuation). This is the large-radius limit of the
// Zwikker-Kosten model used by Ernoult et al. (below).
//
// ---- 3. Radiation from the open end
// The open end is given by its reflection coefficient, from which
//     R = -|R| e^{-2 j k l},   Z_L = Z0 (1 + R) / (1 - R)
// using the fits of F. Silva, Ph. Guillemain, J. Kergomard, B. Mallaroni & A. N. Norris, "Approximation
// formulae for the acoustic radiation impedance of a cylindrical pipe", J. Sound Vib. 322, 255-263 (2009),
// Eqs. 21-22 and Table 1 (non-causal Pade model), fitted to the exact unflanged result of Levine &
// Schwinger and the exact infinitely-flanged result extracted from Zorumski's radiation-impedance matrix,
// within ~2% for ka < 3:
//     |R| = (1 + a1 (ka)^2) / (1 + (beta + a1)(ka)^2 + a2 (ka)^4 + a3 (ka)^6)
//     l/a = eta (1 + b1 (ka)^2) / (1 + b2 (ka)^2 + b3 (ka)^4 + b4 (ka)^6)
//                beta  eta     a1     a2     a3      b1      b2     b3       b4
//     unflanged  1/2   0.6133  0.800  0.266  0.0263  0.0599  0.238  -0.0153  0.00150
//     flanged    1     0.8216  0.730  0.372  0.0231  0.244   0.723  -0.0198  0.00366
// The paper uses e^{-j w t}, where R = -|R| e^{+2 j k l}; with e^{+j w t} the phase changes sign, as above.
// At low frequency Z_L -> Z0 [ beta (ka)^2 / 2 + j eta ka ]: the radiation resistance, and the end
// correction that makes the pipe sound 0.6133 a (unflanged) or 0.8216 a (flanged) longer. The unflanged
// limit is the Levine & Schwinger low-frequency form Z0 [ (ka)^2 / 4 + j 0.6133 ka ] used before; unlike
// that form, the fit stays bounded at high ka (Z_L / Z0 -> ~1). The model is non-causal (frequency domain
// only, which is all this file needs). Above ka = 3.83 the bore carries higher modes than plane waves,
// which nothing here includes.
//
// ---- Modal analysis of the input impedance of wind instruments. (Silva et. al) ----------------------
// Background for section 5, from the literature on modal synthesis of reed instruments:
//   F. Silva, V. Debut, J. Kergomard, C. Vergez, A. Deblevid, Ph. Guillemain, "Simulation of single reed
//     instruments oscillations based on modal decomposition of bore and reed dynamics", ICA 2007
//     (arXiv:0705.2803): the bore's input impedance projected on the modes of the air column.
//   P.-A. Taillard et al., "Modal analysis of the input impedance of wind instruments. Application to the
//     sound synthesis of a clarinet", Applied Acoustics 141, 271-280 (2018): poles identified by Least
//     Squares Complex Exponential (LSCE), then residues by fitting; an excellent fit of a measured impedance
//     needs more poles than there are visible peaks.
// The standard form (with s = j w) is a sum of complex poles s_n and complex residues C_n:
//     Z_in(s) = Z0 sum_n [ C_n / (s - s_n) + conj(C_n) / (s - conj(s_n)) ]
// For an analytic Z_in = N(s) / D(s) (the transmission line of section 1), the poles are the roots of the
// denominator and the residues follow from the residue theorem:
//     D(s_n) = 0,        C_n = N(s_n) / (Z0 D'(s_n))
// and each mode is integrated in time as one complex first-order equation, the pressure being the sum:
//     dp_n/dt = Z0 C_n U + s_n p_n,        p = sum_n 2 Re p_n
// Even with every pole the sum need not reproduce Z_in exactly (a remainder can be left over).
//
// How this compares with ModalModel. One conjugate pair, with s_n = -a_n + j w_d (w_n^2 = a_n^2 + w_d^2), is
//     C / (s - s_n) + conj(C) / (s - conj(s_n)) = (b1 s + b0) / (s^2 + 2 a_n s + w_n^2),
//     b1 = 2 Re C,    b0 = -2 Re(C conj(s_n))
// ModalModel's mode j w C_n / (w_n^2 - w^2 + 2 j a_n w) is this with b0 = 0: the residue's phase is fixed so
// that the pressure follows the modal velocity q' alone. A free (complex) residue adds b0, pressure from the
// modal displacement q as well, which is what fitting peaks and troughs together needs. One pair is passive
// (Re Z >= 0 at every frequency) exactly when
//     0 <= b0 <= 2 a_n b1
// while a free fit can leave that range; ModalModel's b0 = 0 always satisfies it. Section 5 keeps b0 = 0.
//
// ---- 4. Checked against measurements
// A. Ernoult et al., "Benchmark study of pipe input impedance simulations and measurements for
// verification and validation in musical acoustics context", Acta Acustica 10, 51 (2026): 180 mm tubes,
// 14 mm nominal bore, dry air at 25 C (rho 1.1844898 kg/m^3, c 346.28592 m/s, mu 1.83183e-5 kg/(m s),
// gamma 1.402). With those air properties this file gives
//     closed, 13.92 mm bore:  954.6 Hz, 1913.5 Hz, first peak 32.5 dB re Z0   (reference 954.6, 1913.5 Hz, 32.4 dB)
//     open unflanged, 14 mm:  464.79 Hz                                         (reference simulation 464.839 Hz)
//     open, 2 mm flange:      between 461.2 Hz (infinite flange) and 464.8 Hz (unflanged)  (measured 463.4 Hz)
// The paper's references agree with the measured brass tubes to 3 +/- 4 cents (open) and 8 +/- 5 cents
// (closed); measured peaks are lower than the models by 0.4 dB (open) to 2.4 dB (closed).
// (Test: acoustics_pipe_matches_benchmark_tubes.)
//
// ---- 5. The pipe as a part: a modal fit of Z_in
// A pipe is seen from its input end: flow goes in, pressure comes back. The ModalModel's "force" is the
// volume flow U into the input and its "velocity" is the pressure there. Each peak of |Z_in| up to
// omega_max becomes one mode with shape 1:
//     Z_in ~ sum_n j w C_n / (w_n^2 - w^2 + 2 j a_n w),   C_n = 1 / m_n
// For one such resonance the maximum of |Z| is exactly at w_n, its height is C_n / (2 a_n), and the two
// half-power points (|Z| = Zp / sqrt 2) are exactly 2 a_n apart. So each peak is found by a scan and a
// golden-section search, a_n from its half-power points, and C_n = 2 a_n Zp. Where a broad peak does not
// fall to the half-power level within half a resonance spacing on one side, the other side alone gives
// a_n; on neither, the curvature of |Z|^2 at the top does: |Z|^2 ~ Zp^2 / (1 + (w - w_n)^2 / a_n^2), so
//     a_n = sqrt(2 Zp^2 / -(|Z|^2)'')
// Every C_n > 0, so every mode is passive (Re Z >= 0 at all frequencies): the pipe can absorb a reed's
// energy but never supply it.
//
// Overlap. Fitted one at a time, the modes overshoot where peaks overlap: each lower mode adds a
// spring-like (negative) reactance at a higher peak, and nothing cancels it, because the modes above
// omega_max are missing. For the lossless pipe the expansion is exact with all modes (Mittag-Leffler:
// tan kL is a sum of such terms, C_n = 2 Z0 c / L' for every n), and far below their frequencies the
// left-out modes act together as an inertance j w M_tail, M_tail = C sum_{n > N} 1 / w_n^2 (0.3-6% of
// the column's rho L' / S in the pipes tried). So the fit then
//   1. adds M_tail back, as the model's residual flexibility (static compliance = sum C_n / w_n^2 + M_tail,
//      so ModalBank's residual, static minus the kept modes, is exactly M_tail; a model truncated further
//      picks up what it drops), and
//   2. rescales every C_n by |Z_in| / |model| at its own peak until the whole sum, tail included, matches
//      every peak exactly (factors stay positive: every mode, and the tail, stay passive).
// Clarinet bore (0.57 m, 7.5 mm) to 8 kHz, against the exact Z_in over the band: 3.6 -> 1.3 dB rms, every
// peak exact (top peak was +16%); a long narrow bore (1.5 m, 3 mm) 3.3 -> 0.7 dB. In a simulation the Reed
// hears the tail (Exciter::feels_residual_rate): driven with a sinusoidal flow at 48 kHz, the clarinet
// bore's pressure is 0.89 dB rms from exact up to 7 kHz (was 2.8 dB). What remains is mostly the time
// step: troughs high in the band stay too high at 48 kHz (+29% at 3 kHz, +11% at 192 kHz).
// Fitting peaks and troughs exactly would need complex mode strengths (pressure from q as well as q'),
// which ModalModel does not have and which can break passivity.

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
	Complex end_impedance(double w) const;       // Z_L [Pa s/m^3]; infinite for a closed end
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
