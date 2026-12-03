#!/usr/bin/env python3
"""Step 6 checks: radiation, air loading and pipes, against independent calculations.

Usage:  python3 verification/verify_acoustics.py <path to audphys_dump>  [report.md]

  Membrane radiation resistance   power carried to the far field, integrated over the hemisphere
                                  (scipy dblquad of |p|^2 / 2 rho c), with the far-field pressure
                                  computed by quad from the mode shape. The library instead integrates
                                  over wavenumber with a closed-form transform: different method.
  Membrane radiation reactance    the wavenumber integral done by scipy.quad, with the mode's transform
                                  computed numerically from the shape (no Lommel closed form)
  Pipe input impedance            transmission line re-derived here with numpy; flanged end via scipy struve
  Pipe modes                      peaks and half-power widths found on a dense grid with numpy
"""
import subprocess
import sys

import numpy as np

from verify_acoustics_ref import Zin, membrane_R, membrane_X

DUMP = sys.argv[1] if len(sys.argv) > 1 else "build/audphys_dump"
REPORT = sys.argv[2] if len(sys.argv) > 2 else None
lines_out = []
all_pass = True


def run(*args):
    return subprocess.run([DUMP, *map(str, args)], check=True, capture_output=True, text=True).stdout


def report(name, worst, tol, detail=""):
    global all_pass
    ok = worst <= tol
    all_pass &= ok
    line = f"| {name} | {worst:.2e} | {tol:.0e} | {'PASS' if ok else 'FAIL'} | {detail} |"
    print(line)
    lines_out.append(line)


# ---- membrane radiation impedance
worstR = worstX = 0.0
cases = [(0, 1, 0.32, 140), (1, 1, 0.32, 172), (2, 1, 0.32, 258), (0, 2, 0.32, 300), (3, 1, 0.32, 600), (1, 2, 0.1, 2000)]
for m, n, a, f in cases:
    R, X = map(float, run("radmem", m, n, a, f).split())
    Rr, Xr = membrane_R(m, n, a, f), membrane_X(m, n, a, f)
    worstR = max(worstR, abs(R - Rr) / abs(Rr))
    worstX = max(worstX, abs(X - Xr) / abs(Xr))
report("membrane mode radiation resistance", worstR, 1e-6, f"{len(cases)} modes, ka 0.8 to 3.7, vs far-field power")
report("membrane mode radiation reactance", worstX, 1e-5, "vs scipy quad with numerical transform")


# ---- pipes
for L, a, end in [(0.6, 0.0075, "U"), (0.3, 0.02, "F"), (0.5, 0.01, "C")]:
    d = np.loadtxt(run("pipe", L, a, end).splitlines())
    Zr, Ur = Zin(L, a, end, d[:, 0])
    Z = d[:, 1] + 1j * d[:, 2]
    worst = np.max(np.abs(Z - Zr) / np.abs(Zr))
    if end != "C":
        U = d[:, 3] + 1j * d[:, 4]
        worst = max(worst, np.max(np.abs(U - Ur) / np.abs(Ur)))
    report(f"pipe input impedance L={L} a={a} end={end}", worst, 1e-9, "5 Hz to 2 kHz, Z_in and end flow")

    # modes: peaks and half-power widths on a dense grid
    fmax = 3000
    lib = np.loadtxt(run("pipemodes", L, a, end, fmax).splitlines(), ndmin=2)
    f = np.linspace(1.0, fmax * 1.02, 600001)
    mag = np.abs(Zin(L, a, end, f)[0])
    pk = np.where((mag[1:-1] > mag[:-2]) & (mag[1:-1] >= mag[2:]))[0] + 1
    pk = [p for p in pk if f[p] <= fmax]
    worst_f = worst_a = worst_m = 0.0
    for i, p in enumerate(pk):
        half = mag[p] / np.sqrt(2)
        lo = p
        while mag[lo] > half:
            lo -= 1
        hi = p
        while mag[hi] > half:
            hi += 1
        # linear interpolation of the crossings
        fl = f[lo] + (half - mag[lo]) / (mag[lo + 1] - mag[lo]) * (f[lo + 1] - f[lo])
        fh = f[hi - 1] + (half - mag[hi - 1]) / (mag[hi] - mag[hi - 1]) * (f[hi] - f[hi - 1])
        alpha = np.pi * (fh - fl)
        mass = 1 / (2 * alpha * mag[p])
        y0, y1, y2 = mag[p - 1], mag[p], mag[p + 1]  # parabola through the three grid points at the top
        fp = f[p] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (f[1] - f[0])
        worst_f = max(worst_f, abs(lib[i, 0] / (2 * np.pi) - fp) / fp)
        worst_a = max(worst_a, abs(lib[i, 1] - alpha) / alpha)
        worst_m = max(worst_m, abs(lib[i, 2] - mass) / mass)
    ok_count = len(pk) == len(lib)
    report(f"pipe modes L={L} end={end}: frequency", worst_f if ok_count else 1.0, 1e-6, f"{len(pk)} peaks below {fmax} Hz")
    report(f"pipe modes L={L} end={end}: decay rate", worst_a, 2e-3, "half-power width")
    report(f"pipe modes L={L} end={end}: modal mass", worst_m, 2e-3, "1 / (2 alpha |Z_peak|)")

print("ALL PASS" if all_pass else "SOME FAILED")
if REPORT:
    with open(REPORT, "w") as fh:
        fh.write("# Step 6 verification: radiation, air loading, pipes\n\n| check | worst rel. error | tolerance | result | notes |\n|---|---|---|---|---|\n")
        fh.write("\n".join(lines_out) + "\n")
sys.exit(0 if all_pass else 1)
