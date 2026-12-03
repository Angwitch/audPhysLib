#!/usr/bin/env python3
"""Check the sample WAVs end to end: the frequencies actually present in each file, found by FFT,
against mode frequencies computed here independently of the library.

Usage:  python3 verification/analyze_wavs.py <samples dir> [report.md]

  guitar_E4_PL012.wav        harmonics n f1, f1 = sqrt(T/mu) / 2L from D'Addario's tension and unit weight
  glockenspiel_A6_single.wav symmetric free-free modes from the finite-element model in verify_scipy.py
  timpani_packer_ideal.wav   j_mn / a * sqrt(T/sigma) / 2 pi with scipy.special.jn_zeros
"""
import os
import sys

import numpy as np
from scipy.io import wavfile
from scipy.special import jn_zeros, jv

DIR = sys.argv[1] if len(sys.argv) > 1 else "samples"
REPORT = sys.argv[2] if len(sys.argv) > 2 else None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fem import timoshenko_fem  # noqa: E402
out, all_pass = [], True


def spectrum(name, seconds=None, channel=0, start=0.0):
    rate, x = wavfile.read(os.path.join(DIR, name))
    if x.ndim == 2:
        x = x[:, channel]
    x = x[int(start * rate):]
    if seconds:
        x = x[: int(seconds * rate)]
    x = x.astype(float) / np.max(np.abs(x))
    assert np.all(np.isfinite(x))
    win = np.hanning(len(x))
    n = 1 << int(np.ceil(np.log2(len(x) * 8)))  # zero-pad for fine bins
    X = np.abs(np.fft.rfft(x * win, n))
    return np.fft.rfftfreq(n, 1 / rate), 20 * np.log10(X / X.max() + 1e-300)


def peak_near(f, dB, f0, rel=0.01):
    """Highest bin within +-rel of f0, refined by fitting a parabola through it and its neighbours."""
    m = (f > f0 * (1 - rel)) & (f < f0 * (1 + rel))
    i = np.flatnonzero(m)[np.argmax(dB[m])]
    a, b, c = dB[i - 1], dB[i], dB[i + 1]
    p = 0.5 * (a - c) / (a - 2 * b + c)
    return f[i] + p * (f[1] - f[0]), b


def check(file, label, expected, tol_cents=1.0, seconds=None, channel=0):
    global all_pass
    f, dB = spectrum(file, seconds, channel)
    for name, f0 in expected:
        fp, level = peak_near(f, dB, f0)
        cents = 1200 * np.log2(fp / f0)
        ok = abs(cents) <= tol_cents and level > -80
        all_pass &= ok
        row = f"| {label} {name} | {f0:.2f} | {fp:.2f} | {cents:+.3f} | {level:.0f} dB | {'PASS' if ok else 'FAIL'} |"
        print(row); out.append(row)


hdr = ["| File / mode | Expected [Hz] | Found in WAV [Hz] | Error [cents] | Level | Result |", "|---|---|---|---|---|---|"]
print("\n".join(hdr)); out += hdr

# Guitar: D'Addario PL012, 25.5" scale, unit weight 0.00003190 lb/in, tension 23.36 lb.
# Expected pitch from the *unit weight* (the WAV was built from the tension), so the two published
# numbers are tested against each other as well as the synthesis.
L = 25.5 * 0.0254
mu = 0.00003190 * 0.45359237 / 0.0254
T = 23.36 * 4.4482216152605
f1 = np.sqrt(T / mu) / (2 * L)
check("guitar_E4_PL012.wav", "guitar E4, harmonic", [(f"n={n}", n * f1) for n in range(1, 9)])

# Glockenspiel a3 bar: Sonor steel 20 x 2 mm, 76.4 mm long; same assumed material as the example
E, rho, nu, w, t, Lb = 206e9, 7850.0, 0.29, 0.020, 0.002, 0.0764
kp = 10 * (1 + nu) / (12 + 11 * nu)
modes = timoshenko_fem(Lb, w * t, w * t ** 3 / 12, E, nu, rho, kp, "F", "F", 600, 6) / (2 * np.pi)
check("glockenspiel_A6_single.wav", "glockenspiel A6, free-free", [(f"mode {k + 1}", modes[k]) for k in range(3)])

# Timpani: Packer's head, ideal membrane
a, Tm, sigma = 0.32, 5360.0, 0.262
c = np.sqrt(Tm / sigma)
check("timpani_packer_ideal.wav", "timpani", [(f"({m},{n})", jn_zeros(m, n)[-1] / a * c / (2 * np.pi))
                                             for m, n in [(0, 1), (1, 1), (2, 1), (0, 2), (3, 1), (1, 2), (4, 1)]])

# Bowed string: Helmholtz motion repeats every round trip, so the pitch is the string's c / 2L = 440 Hz
# (bowing can pull it very slightly flat; allow 5 cents). Harmonics 2 and 3 follow.
check("bowed_string_A4.wav", "bowed A4, harmonic", [(f"n={n}", 440.0 * n) for n in (1, 2, 3)], tol_cents=5.0)

# Sympathetic strings: three strings share a bridge (mass mb on spring Kb). The two E4 strings split into
#   opposite phase: the strings pull against each other, the bridge stays still -> exactly the fixed-end E4
#   in phase:       the bridge moves with them -> roots of  Kb - mb w^2 + sum_s T k cot(k L_s) = 0,  k = w / c
# an exact reference with no mode truncation. They are 0.69 Hz apart (the slow beat by which the two
# strings trade energy), so this check uses a rectangular window, which resolves them in 4 s.
from scipy.optimize import brentq
Ts = 23.36 * 4.4482216152605; Ls = 25.5 * 0.0254; mus = Ts / (2 * Ls * 329.628) ** 2; cs = np.sqrt(Ts / mus)
mb = 0.05; Kb = mb * (2 * np.pi * 180) ** 2
lengths = [Ls, Ls, Ls * 2 ** (-1 / 12)]
g = lambda w: Kb - mb * w * w + sum(Ts * (w / cs) / np.tan(w / cs * L) for L in lengths)
w_in = brentq(g, 2 * np.pi * 329.7, 2 * np.pi * 331.0)
expected = [("opposite phase (bridge still)", 329.628), ("in phase (bridge moving)", w_in / (2 * np.pi))]
rate, xs = wavfile.read(os.path.join(DIR, "sympathetic_strings.wav"))
xr = xs[:, 1].astype(float)
n = 1 << int(np.ceil(np.log2(len(xr) * 16)))
X = np.abs(np.fft.rfft(xr, n)); fr = np.fft.rfftfreq(n, 1 / rate)
for name, f0 in expected:
    m = (fr > f0 - 0.3) & (fr < f0 + 0.3)
    k = np.flatnonzero(m)[np.argmax(X[m])]
    is_peak = X[k] >= X[k - 1] and X[k] >= X[k + 1] and k not in (np.flatnonzero(m)[0], np.flatnonzero(m)[-1])
    cents = 1200 * np.log2(fr[k] / f0)
    ok = is_peak and abs(cents) < 0.5
    all_pass &= ok
    row = f"| sympathetic E4, untouched string, {name} | {f0:.3f} | {fr[k]:.3f} | {cents:+.3f} | peak | {'PASS' if ok else 'FAIL'} |"
    print(row); out.append(row)

# Piano C4 (Chaigne & Askenfelt data): partials at n f1 sqrt(1 + B n^2), the stiff-string law, computed
# here from the string data alone. Partial 10 is ~32 cents sharp of 10 f1, so a flexible-string model
# would fail this check.
Lp, mup, Tp, rp, Ep = 0.62, 3.93e-3 / 0.62, 670.0, 5e-4, 2.02e11
f1p = np.sqrt(Tp / mup) / (2 * Lp)
Bp = np.pi ** 2 * Ep * (np.pi * rp ** 4 / 4) / (Tp * Lp ** 2)
# (first note only: the file joins three notes, and the restarts bias the fundamental's estimate by ~1 cent)
check("piano_C4_dynamics.wav", "piano C4, partial", [(f"n={n}", n * f1p * np.sqrt(1 + Bp * n * n)) for n in (1, 2, 3, 5, 8, 10, 12)],
      tol_cents=0.5, seconds=2.5)

# Free steel disc: modes from Leissa's free-edge equation solved in scipy (verification/plates_ref.py)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plates_ref  # noqa: E402
nu_d, a_d, h_d = 0.29, 0.15, 0.002
D_d = 200e9 * h_d ** 3 / (12 * (1 - nu_d ** 2))
scale_d = np.sqrt(D_d / (7850 * h_d)) / a_d ** 2 / (2 * np.pi)
disc = [(f"({m},1)", plates_ref.roots("F", nu_d, m, 6)[0] ** 2 * scale_d) for m in (2, 0, 3, 1, 4)]
check("plate_disc_free.wav", "free disc, mode", disc, tol_cents=0.5)

# ---- Step 6 ------------------------------------------------------------------------------------
# Air-loaded timpani: each (m, 1) mode's frequency solved here, independently of the library, from
#     w^2 = K_n / (m_n + 2 X(w) / w)      (air on both faces; X from verify_acoustics.membrane_X, scipy)
import verify_acoustics_ref as var  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
a_t, T_t, s_t = 0.32, 5360.0, 0.262
c_t = np.sqrt(T_t / s_t)
air_modes = []
for m in (1, 2, 3, 4):
    j = jn_zeros(m, 1)[-1]
    mass = s_t * np.pi * a_t ** 2 * jv(m + 1, j) ** 2 / 2
    K = mass * (j * c_t / a_t) ** 2
    g = lambda w: w * w * (mass + 2 * var.membrane_X(m, 1, a_t, w / (2 * np.pi)) / w) - K
    w_air = brentq(g, 0.5 * j * c_t / a_t, j * c_t / a_t, xtol=1e-6)
    air_modes.append((f"({m},1)", w_air / (2 * np.pi)))
check("timpani_air.wav", "air-loaded timpani (left mic)", air_modes, tol_cents=1.0)

# Clarinet: plays near the bore's first impedance peak (found here with numpy from the
# transmission-line impedance), and inside the mouthpiece the even harmonics are weak.
f = np.linspace(100, 200, 200001)
Zc = np.abs(var.Zin(0.57, 0.0075, "U", f)[0])
f_bore = f[np.argmax(Zc)]
fr, dBr = spectrum("clarinet_D3.wav", seconds=0.5, channel=1, start=0.5)
fp, _ = peak_near(fr, dBr, f_bore, rel=0.05)
cents = 1200 * np.log2(fp / f_bore)
ok = abs(cents) < 15
all_pass &= ok
row = f"| clarinet D3 playing frequency vs first bore resonance | {f_bore:.2f} | {fp:.2f} | {cents:+.3f} | (<15 cents) | {'PASS' if ok else 'FAIL'} |"
print(row); out.append(row)
levels = [peak_near(fr, dBr, h * fp, rel=0.005)[1] for h in range(1, 9)]
worst_even = max(levels[h - 1] - max(levels[h - 2], levels[h]) for h in (2, 4, 6))
ok = worst_even < -30
all_pass &= ok
row = f"| clarinet mouthpiece: even harmonics below odd neighbours | - | - | - | {worst_even:.0f} dB (< -30) | {'PASS' if ok else 'FAIL'} |"
print(row); out.append(row)

# ---- Step 7 ------------------------------------------------------------------------------------
# Marimba bar tuned by the library: the second half of the file is the carved bar; its first two modes
# should be on the design targets, 220 Hz and two octaves above (880 Hz). The cords holding the bar
# (2 kN/m springs at the nodes) move them slightly, so 2 cents.
rate_m, xm = wavfile.read(os.path.join(DIR, "marimba_bar.wav"))
seg = xm[len(xm) // 2:].astype(float)
win = np.hanning(len(seg))
nfft = 1 << int(np.ceil(np.log2(len(seg) * 8)))
Xm = np.abs(np.fft.rfft(seg * win, nfft))
fm = np.fft.rfftfreq(nfft, 1 / rate_m)
dBm = 20 * np.log10(Xm / Xm.max() + 1e-300)
for name, f0 in (("mode 1 (A3)", 220.0), ("mode 2 (A5)", 880.0)):
    fp, level = peak_near(fm, dBm, f0)
    cents = 1200 * np.log2(fp / f0)
    ok = abs(cents) <= 2.0 and level > -60
    all_pass &= ok
    row = f"| tuned marimba bar {name} | {f0:.2f} | {fp:.2f} | {cents:+.3f} | {level:.0f} dB | {'PASS' if ok else 'FAIL'} |"
    print(row); out.append(row)

print("\nALL PASS" if all_pass else "\nSOME CHECKS FAILED")
if REPORT:
    with open(REPORT, "w") as fh:
        fh.write("\n".join(out) + "\n")
sys.exit(0 if all_pass else 1)
