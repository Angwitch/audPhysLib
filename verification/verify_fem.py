#!/usr/bin/env python3
"""Step 7 checks: finite-element parts against independent calculations.

Usage:  python3 verification/verify_fem.py <path to audphys_dump>  [report.md]

  Membrane with a hole    annulus (radii 1 and 0.4, both edges fixed): exact frequencies are the roots of
                          J_m(k) Y_m(0.4 k) - J_m(0.4 k) Y_m(k) = 0, found here with scipy
  Free square plate       Rayleigh-Ritz with 14 x 14 Legendre polynomials (an upper bound converging from
                          above; the library's Morley elements converge from below); also Leissa's table
  Tapered wood plate      spruce, grain at 30 degrees (all six bending stiffnesses non-zero), thickness
                          3 -> 2 mm, simply supported: Rayleigh-Ritz with x(a-x) y(b-y) times 20 x 20
                          polynomials (upper bounds); the elements give lower bounds
  Undercut bar            Timoshenko beam with a smooth arch: linear elements with one-point shear
                          integration (a different element), 4000 and 8000 of them, Richardson-extrapolated
"""
import subprocess
import sys

import numpy as np
from numpy.polynomial import legendre as Lg
from numpy.polynomial import polynomial as P
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import jv, yv
from scipy import sparse
from scipy.sparse.linalg import eigsh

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


# ---- annulus --------------------------------------------------------------------------------------
b = 0.4
exact = []
for m in range(0, 12):
    f = lambda k: jv(m, k) * yv(m, b * k) - jv(m, b * k) * yv(m, k)
    ks = np.linspace(0.5, 12.5, 6000)
    v = f(ks)
    for i in range(len(ks) - 1):
        if v[i] * v[i + 1] < 0:
            r = brentq(f, ks[i], ks[i + 1], xtol=1e-14)
            if r < 12.0:
                exact += [r] * (1 if m == 0 else 2)
exact = np.sort(exact)
fem = np.array([float(x) for x in run("femannulus", 0.02).split()])
n = min(len(exact), len(fem))
ok_count = len(exact) == len(fem)
report("annular membrane (hole): all modes below k = 12", np.max(np.abs(fem[:n] / exact[:n] - 1)) if ok_count else 1.0, 3e-4,
       f"{len(exact)} modes; scipy Bessel cross-product roots")


# ---- Rayleigh-Ritz plates ----------------------------------------------------------------------------
def ritz_plate(a, b_, Dfun, rhoh, simply_supported, N=14, nq=48):
    """Lowest eigenvalues of int k^T D k = w^2 int rho h w^2 over [0,a] x [0,b], basis
    f(x) P_i(xi) * f(y) P_j(eta), f = 1 (free) or (1 - xi^2) (simply supported)."""
    xg, wg = Lg.leggauss(nq)
    polys = []
    for i in range(N):
        c = np.zeros(i + 1)
        c[i] = 1
        p = P.Polynomial(Lg.leg2poly(c))
        if simply_supported:
            p = p * P.Polynomial([1, 0, -1])
        polys.append(p)
    V0 = np.array([p(xg) for p in polys])
    V1 = np.array([p.deriv(1)(xg) for p in polys])
    V2 = np.array([p.deriv(2)(xg) for p in polys])
    sx, sy = 2 / a, 2 / b_
    X = (xg + 1) / sx
    Y = (xg + 1) / sy
    nb = N * N
    K = np.zeros((nb, nb))
    M = np.zeros((nb, nb))
    jac = 1 / (sx * sy)
    for qi in range(nq):
        for qj in range(nq):
            w = wg[qi] * wg[qj] * jac
            D = Dfun(X[qi], Y[qj])
            phi = np.outer(V0[:, qi], V0[:, qj]).ravel()
            kxx = np.outer(V2[:, qi], V0[:, qj]).ravel() * sx * sx
            kyy = np.outer(V0[:, qi], V2[:, qj]).ravel() * sy * sy
            kxy = 2 * np.outer(V1[:, qi], V1[:, qj]).ravel() * sx * sy
            B = np.vstack([kxx, kyy, kxy])
            K += w * B.T @ D @ B
            M += w * rhoh(X[qi], Y[qj]) * np.outer(phi, phi)
    vals = eigh(K, M, eigvals_only=True)
    return np.sqrt(np.clip(vals, 0, None))


def bending(Ex, Ey, nu, G, h, ang):
    nyx = nu * Ey / Ex
    den = 1 - nu * nyx
    Q = np.array([[Ex / den, nu * Ey / den, 0], [nu * Ey / den, Ey / den, 0], [0, 0, G]])
    c, s = np.cos(ang), np.sin(ang)
    # rotate the stiffness to the plate axes (engineering shear strain)
    T = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])
    R = np.diag([1, 1, 2])
    Tbar = R @ T @ np.linalg.inv(R)
    Qb = np.linalg.inv(T) @ Q @ Tbar
    return h ** 3 / 12 * Qb


# free square, D = 1, rho h = 1, nu = 0.3
Diso = np.array([[1, 0.3, 0], [0.3, 1, 0], [0, 0, 0.35]])
rz = ritz_plate(1.0, 1.0, lambda x, y: Diso, lambda x, y: 1.0, False)
rz = rz[rz > 1e-3][:9]
lines = run("femplate", "free_square").splitlines()
f1 = np.array(lines[0].split(), float)
f2 = np.array(lines[1].split(), float)
rich = (4 * f2 - f1) / 3
report("free square plate: finer mesh vs Ritz", np.max(np.abs(f2 / rz - 1)), 2e-3, "9 modes; Morley h = 1/100")
report("free square plate: Richardson vs Ritz", np.max(np.abs(rich / rz - 1)), 3e-4, "Ritz 196 terms (upper bound)")
leissa = np.array([13.468, 19.596, 24.270, 34.801, 34.801, 61.093, 61.093, 63.686, 69.264])
report("free square plate: Ritz vs Leissa (1969)", np.max(np.abs(rz / leissa - 1)), 1e-3, "published to 4-5 digits")

# tapered spruce, grain at 30 degrees, simply supported
ang = np.pi / 6
# (the rotated grain adds a twisting term to the edge condition, which polynomials capture slowly:
# Ritz is still converging from above here, by ~1e-3 between 14 and 20 terms per direction)
rz = ritz_plate(0.5, 0.3, lambda x, y: bending(12e9, 0.9e9, 0.37, 0.72e9, 0.003 - 0.002 * x, ang),
                lambda x, y: 420.0 * (0.003 - 0.002 * x), True, N=20, nq=56)
lines = run("femplate", "taper_ortho").splitlines()
f1 = np.array(lines[0].split(), float)
f2 = np.array(lines[1].split(), float)
rich = (4 * f2 - f1) / 3
n = len(f2)
report("tapered spruce plate, grain 30 deg: finer mesh vs Ritz", np.max(np.abs(f2 / rz[:n] - 1)), 1.5e-2, f"{n} modes up to 900 Hz")
report("tapered spruce plate, grain 30 deg: Richardson vs Ritz", np.max(np.abs(rich / rz[:n] - 1)), 2.5e-3, "Ritz 400 terms")
report("tapered spruce plate: bracket (elements below, Ritz above), violations", float(np.sum(f2 > rz[:n])), 0, "lower and upper bounds")


# ---- undercut beam ----------------------------------------------------------------------------------
def beam_linear(n_el):
    L, E, G, rho, wdt = 0.4, 2.0e10, 1.5e9, 1000.0, 0.05
    le = L / n_el
    rows, cols, kv, mv = [], [], [], []
    for e in range(n_el):
        x = (e + 0.5) * le
        t = 0.020 - 0.012 * 0.5 * (1 - np.cos(2 * np.pi * x / L))
        A, I = wdt * t, wdt * t ** 3 / 12
        Kb = E * I / le * np.array([[0, 0, 0, 0], [0, 1, 0, -1], [0, 0, 0, 0], [0, -1, 0, 1]])
        Bs = np.array([-1 / le, -0.5, 1 / le, -0.5])  # w' - psi at the midpoint (one-point rule)
        Ke = Kb + 5 / 6 * G * A * le * np.outer(Bs, Bs)
        Me = le / 6 * np.array([[2 * rho * A, 0, rho * A, 0], [0, 2 * rho * I, 0, rho * I],
                                [rho * A, 0, 2 * rho * A, 0], [0, rho * I, 0, 2 * rho * I]])
        idx = np.arange(2 * e, 2 * e + 4)
        r, c = np.meshgrid(idx, idx, indexing="ij")
        rows += list(r.ravel()); cols += list(c.ravel()); kv += list(Ke.ravel()); mv += list(Me.ravel())
    nd = 2 * (n_el + 1)
    K = sparse.csc_matrix((kv, (rows, cols)), shape=(nd, nd))
    M = sparse.csc_matrix((mv, (rows, cols)), shape=(nd, nd))
    vals = eigsh(K, k=12, M=M, sigma=-1.0, which="LM", return_eigenvectors=False)
    w = np.sqrt(np.clip(np.sort(vals), 0, None))
    return w[w > 1.0]


w1, w2 = beam_linear(4000), beam_linear(8000)
ref = (4 * w2 - w1) / 3
lib = np.array([float(x) for x in run("fembeam", 0).split()])
n = len(lib)
report("undercut bar (free-free): library vs independent beam elements", np.max(np.abs(lib / ref[:n] - 1)), 3e-5,
       f"{n} modes up to 12 kHz; ratios {lib[1] / lib[0]:.3f}, {lib[2] / lib[0]:.3f}")

print("ALL PASS" if all_pass else "SOME FAILED")
if REPORT:
    with open(REPORT, "w") as fh:
        fh.write("# Step 7 verification: finite elements\n\n| check | worst rel. error | tolerance | result | notes |\n|---|---|---|---|---|\n")
        fh.write("\n".join(lines_out) + "\n")
sys.exit(0 if all_pass else 1)
