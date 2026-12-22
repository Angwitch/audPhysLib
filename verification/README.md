# Verification against scipy

Four scripts check the library against references computed independently in Python.

```
cmake -S . -B build && cmake --build build
python3 verification/verify_scipy.py build/audphys_dump verification/report_scipy.md
python3 verification/verify_acoustics.py build/audphys_dump verification/report_step6.md
python3 verification/verify_fem.py build/audphys_dump verification/report_step7.md
(cd samples && for e in ../build/{guitar_ej16,glockenspiel_sonor,timpani_packer,timpani_air,clarinet,sympathetic_strings,bowed_string,piano_c4,plate_disc,marimba_bar,guitar_top}; do $e; done)
python3 verification/analyze_wavs.py samples verification/report_wavs.md
```

Requires numpy and scipy. Each script exits non-zero if any check fails.

The studio's instruments (apps/daw) are checked natively by `daw_render_check`, which measures the pitch in
rendered notes; `report_builds.txt` holds its output for the standard instruments, every note of the
guitar, the pitch and dynamics lines, and every construction control at both ends of its range:

```
(./build/daw_render_check; ./build/daw_render_check guitar-frets; ./build/daw_render_check expression; ./build/daw_render_check builds)
```

| Script | What it checks | Reference |
|---|---|---|
| `verify_scipy.py` | Bessel J, Y (11 orders incl. negative/fractional, x = 0.01 to 3000) | `scipy.special.jv`, `yv` |
| | Bessel zero table, all 930 entries | `scipy.special.jn_zeros` |
| | Bessel I, K (scaled), 7 orders, x = 0.01 to 1000 | `scipy.special.ive`, `kve` |
| | Struve H_0, H_1, H_2, H_4, x = 0.01 to 1000 | `scipy.special.struve` |
| | FFT and real FFT, 15 lengths from 1 to 65536 (primes included) | `numpy.fft` |
| | Symmetric and generalized eigenvalues | `scipy.linalg.eigh` |
| | Oscillators: undamped, under-, critically and over-damped, driven, resonance | `scipy.integrate.solve_ivp` |
| | Timoshenko bars, all 10 end-condition pairs, slender (s=140) and thick (s=10) | `fem.py`: an independent finite-element model |
| | A plucked string part played by an Instrument | exact closed-form modal solution (to 2e-13) |
| | Circular plate frequencies, 180 roots, clamped / simply supported / free | Leissa's closed-form equations in scipy (`plates_ref.py`) |
| | Plate mode shapes: Rayleigh quotient = lambda^4, shapes, modal masses | scipy `quad` energy integrals |
| | Stiff (piano) string, 30 partials | Hermite-element beam under tension (`fem.py`) |
| | Bar static compliance, 6 end conditions, slender and thick | Timoshenko FEM static solve (`fem.py`) |
| `verify_acoustics.py` | Radiation resistance of circular-membrane modes | power reaching the far field, integrated over the hemisphere (scipy `quad`) |
| | Radiation reactance (the air carried along) | wavenumber integral in scipy with the mode's transform computed numerically (no closed form) |
| | Pipe input impedance and end flow, three ends | transmission line re-derived in numpy; flanged end with `scipy.special.struve` |
| | Pipe modes: frequency, decay rate, modal mass of every peak | peaks and half-power widths found on a 600,000-point grid |
| `verify_fem.py` | Membrane with a hole (annulus), every mode below k = 12 | roots of the Bessel cross-product equation (scipy) |
| | Free square plate, 9 modes | Rayleigh-Ritz with 196 Legendre polynomials (upper bounds), and Leissa's table |
| | Tapered spruce plate, grain at 30 degrees, simply supported, 28 modes | Rayleigh-Ritz, 400 terms; elements must sit below (lower bounds) |
| | Rosewood bar with a smooth undercut, 10 modes | a different beam element (linear, one-point shear), 4000 and 8000 elements, extrapolated |
| `shell_ref.py` | Curved plates: the lowest modes of a cymbal, a tube and a bell (prints the reference values used in `tests/test_fem.cpp`; no report) | thin shells of revolution, Rayleigh-Ritz with Legendre polynomials, no elements |
| `analyze_wavs.py` | Frequencies actually present in the sample WAVs (FFT peaks), including the bowed string's pitch, both normal modes of the sympathetic strings, the air-loaded timpani's (m, 1) modes (against a self-consistent scipy solution) the clarinet's pitch and missing even harmonics, and the tuned marimba bar's 220 / 880 Hz | published specs + scipy / FEM / exact bridge equation |

`dump.cpp` is a small C++ program that prints library values for the Python side to read.

## A note on reference accuracy

Several references are finite-element models. Refining them helps only up to a point: for slender bars
and stiff strings the finest meshes are ill-conditioned and the *reference* loses digits (it gets worse,
not better, as elements shrink). Each script uses the mesh where the reference is most accurate and says so.

## Bugs these checks found (both fixed, both now have C++ regression tests)

1. **Missing hinged-hinged mode.** Hinged-hinged Timoshenko bars have a pure-shear mode exactly at the
   cutoff frequency (W = 0, Psi constant). The root scan stepped around the cutoff and never saw it.
   Only the FEM comparison revealed it, because it changes the mode *count*, not any frequency.
2. **Bessel reflection roundoff.** `cos(2.5 pi)` evaluates to ~3e-16, not 0; multiplied by the huge
   `Y_2.5(0.01)` it made `Y_{-2.5}(0.01)` wrong by 1e-4 relative. Fixed with exact `cospi`/`sinpi`.

Also tightened: the large-x asymptotic Bessel series was only good to ~1e-8 near x = 25; it is now
used only above x = 1000, giving ~1e-12 everywhere and making the zero table accurate to ~2e-15.
