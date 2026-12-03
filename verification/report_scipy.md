| Check | Worst error | Tolerance | Result | Notes |
|---|---|---|---|---|
| Bessel J, Y (x <= 2) | 2.86e-14 | 1e-12 | PASS | 418 points; worst at v=30, x=0.447 |
| Bessel J, Y (2 < x <= 1000) | 5.18e-12 | 1e-11 | PASS | 484 points; worst at v=20, x=673 |
| Bessel J, Y (x > 1000) | 4.94e-13 | 1e-12 | PASS | 99 points; worst at v=20, x=2.39e+03 |
| Bessel zeros j_mn, m 0-30, n 1-30 | 2.45e-15 | 1e-12 | PASS | 930 zeros vs scipy.special.jn_zeros |
| Bessel I, K scaled (7 orders, x 0.01-1000) | 8.31e-14 | 1e-12 | PASS | 427 points vs scipy ive / kve |
| Struve H_0, H_1, H_2, H_4 (x 0.01-1000) | 3.37e-12 | 1e-11 | PASS | 324 points vs scipy struve; worst n=0, x=866 |
| FFT (complex), 15 lengths 1-65536 | 6.48e-14 | 1e-12 | PASS | vs numpy.fft.fft; error / sqrt(N) |
| rFFT (real input) | 2.68e-15 | 1e-12 | PASS | vs numpy.fft.rfft; error / sqrt(N) |
| Symmetric eigenvalues (Jacobi), n up to 60 | 3.89e-15 | 1e-13 | PASS | vs scipy.linalg.eigh |
| Generalized eigenvalues K v = l M v | 1.33e-14 | 1e-13 | PASS | vs scipy.linalg.eigh(A, M) |
| Oscillator, undamped | 4.45e-12 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Oscillator, underdamped | 1.27e-12 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Oscillator, critical | 6.89e-13 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Oscillator, overdamped | 6.51e-11 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Oscillator, driven | 2.12e-10 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Oscillator, resonance | 2.24e-12 | 1e-08 | PASS | x and v vs solve_ivp, relative to peak |
| Bar F-F, slender, s=140 (glockenspiel bar) | 2.11e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar C-F, slender, s=140 (glockenspiel bar) | 1.83e-08 | 1e-06 | PASS | 8 modes (FEM finds 8) |
| Bar C-C, slender, s=140 (glockenspiel bar) | 3.26e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar H-H, slender, s=140 (glockenspiel bar) | 2.39e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar F-S, slender, s=140 (glockenspiel bar) | 1.72e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar C-H, slender, s=140 (glockenspiel bar) | 2.81e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar S-S, slender, s=140 (glockenspiel bar) | 2.39e-08 | 1e-06 | PASS | 7 modes (FEM finds 7) |
| Bar H-S, slender, s=140 (glockenspiel bar) | 2.11e-08 | 1e-06 | PASS | 8 modes (FEM finds 8) |
| Bar F-F, thick, s=10 | 3.05e-08 | 1e-06 | PASS | 48 modes (FEM finds 48) |
| Bar C-F, thick, s=10 | 6.37e-08 | 1e-06 | PASS | 49 modes (FEM finds 49) |
| Bar C-C, thick, s=10 | 4.01e-08 | 1e-06 | PASS | 48 modes (FEM finds 48) |
| Bar H-H, thick, s=10 | 8.33e-10 | 1e-06 | PASS | 49 modes (FEM finds 49) |
| Bar F-S, thick, s=10 | 4.56e-08 | 1e-06 | PASS | 49 modes (FEM finds 49) |
| Bar C-H, thick, s=10 | 3.77e-08 | 1e-06 | PASS | 49 modes (FEM finds 49) |
| Bar S-S, thick, s=10 | 6.85e-10 | 1e-06 | PASS | 48 modes (FEM finds 48) |
| Bar H-S, thick, s=10 | 9.56e-09 | 1e-06 | PASS | 49 modes (FEM finds 49) |
| Bar static compliance (Timoshenko) | 2.49e-08 | 5e-08 | PASS | 6 end conditions x 3 point pairs x 2 thicknesses vs FEM static solve |
| Circular plate frequencies (clamped, simply supported, free) | 7.71e-16 | 1e-11 | PASS | 180 roots, m 0-5, two Poisson ratios, vs Leissa's equations in scipy |
| Plate shapes: Rayleigh quotient = lambda^4 | 3.77e-15 | 1e-09 | PASS | 15 modes, all three edges, energy integrals by scipy quad |
| Plate shapes vs scipy | 8.19e-15 | 1e-10 | PASS | radial shape and the ModalModel's shape on a grid |
| Plate modal masses | 1.55e-14 | 1e-10 | PASS | vs scipy quad of rho h W^2 over the disc |
| Stiff (piano) string, 30 partials | 1.11e-09 | 1e-08 | PASS | Chaigne-Askenfelt C4 vs Hermite-element beam under tension |
| Plucked string part vs exact modal solution | 1.41e-13 | 1e-12 | PASS | 4800 samples, 10 modes |
