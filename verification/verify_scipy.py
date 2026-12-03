#!/usr/bin/env python3
"""Compare audPhysLib against scipy / independent methods.

Usage:  python3 verification/verify_scipy.py <path to audphys_dump>  [report.md]

Each section prints the worst error found and PASS/FAIL against a stated tolerance.
Library values come from the C++ program verification/dump.cpp; reference values are
computed here, independently:
  Bessel J, Y          scipy.special.jv / yv
  Bessel zeros         scipy.special.jn_zeros
  Oscillators          scipy.integrate.solve_ivp (numerical ODE integration)
  Timoshenko bars      a finite-element model written below (scipy.sparse eigen-solver);
                       it shares no code or method with the library's frequency equations
  PlayString           exact closed-form modal solution, evaluated in double precision
"""
import subprocess
import sys

import numpy as np
from scipy import integrate
from scipy.linalg import eigh
from scipy.special import ive, jn_zeros, jv, kve, struve, yv

from fem import stiff_string_fem, timoshenko_fem, timoshenko_static
import plates_ref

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


# ---- Bessel functions --------------------------------------------------------------
def check_bessel():
    d = np.loadtxt(run("bessel").splitlines())
    v, x, J, Y = d.T
    Jr, Yr = jv(v, x), yv(v, x)
    # Error scale: where the function oscillates (x > |v|) its natural size is the envelope
    # sqrt(2/(pi x)); elsewhere it is monotone and a plain relative error is meaningful.
    env = np.sqrt(2 / (np.pi * x))
    osc = x > np.abs(v)
    eJ = np.abs(J - Jr) / np.where(osc, np.maximum(np.abs(Jr), env), np.abs(Jr))
    eY = np.abs(Y - Yr) / np.where(osc, np.maximum(np.abs(Yr), env), np.abs(Yr))
    fin = np.isfinite(Jr) & np.isfinite(Yr) & (np.abs(Jr) > 1e-280) & (np.abs(Yr) < 1e280)
    for label, mask in [("x <= 2", x <= 2), ("2 < x <= 1000", (x > 2) & (x <= 1000)), ("x > 1000", x > 1000)]:
        m = fin & mask
        i = np.argmax(np.maximum(eJ, eY) * m)
        tol = 1e-11 if label.startswith("2 <") else 1e-12  # Steed's error grows slowly with x
        report(f"Bessel J, Y ({label})", max(eJ[m].max(), eY[m].max()), tol,
               f"{m.sum()} points; worst at v={v[i]:g}, x={x[i]:.3g}")


def check_zeros():
    d = np.loadtxt(run("zeros").splitlines())
    worst = 0.0
    for m in range(31):
        lib = d[d[:, 0] == m][:, 2]
        ref = jn_zeros(m, len(lib))
        worst = max(worst, np.max(np.abs(lib - ref) / ref))
    report("Bessel zeros j_mn, m 0-30, n 1-30", worst, 1e-12, "930 zeros vs scipy.special.jn_zeros")


def check_modified_bessel_struve():
    raw = [l.split() for l in run("special").splitlines()]
    ik = np.array([[float(t) for t in r[1:]] for r in raw if r[0] == "IK"])
    v, x, I, K = ik.T
    eI = np.abs(I - ive(v, x)) / np.abs(ive(v, x))
    eK = np.abs(K - kve(np.abs(v), x)) / kve(np.abs(v), x)
    report("Bessel I, K scaled (7 orders, x 0.01-1000)", max(eI.max(), eK.max()), 1e-12,
           f"{len(x)} points vs scipy ive / kve")
    h = np.array([[float(t) for t in r[1:]] for r in raw if r[0] == "H"])
    n, x, H = h.T
    ref = struve(n, x)
    # where H_n oscillates around Y_n its natural size is the envelope sqrt(2/(pi x))
    scale = np.maximum(np.abs(ref), np.where(x > 6, np.sqrt(2 / (np.pi * x)), 0))
    e = np.abs(H - ref) / scale
    i = np.argmax(e)
    report("Struve H_0, H_1, H_2, H_4 (x 0.01-1000)", e.max(), 1e-11,
           f"{len(x)} points vs scipy struve; worst n={n[i]:g}, x={x[i]:.3g}")


# ---- FFT and linear algebra ---------------------------------------------------------
def check_fft():
    worst_c, worst_r, sizes = 0.0, 0.0, [1, 2, 3, 5, 8, 13, 64, 97, 100, 256, 1000, 1024, 4801, 48000, 65536]
    for n in sizes:
        rows = [l.split() for l in run("fft", n).splitlines()]
        C = np.array([complex(float(a), float(b)) for t, a, b in rows if t == "C"])
        R = np.array([complex(float(a), float(b)) for t, a, b in rows if t == "R"])
        k = np.arange(n)
        x = np.sin(0.37 * k.astype(float) ** 2) + 1j * np.cos(1.3 * k)
        ref = np.fft.fft(x)
        refr = np.fft.rfft(x.real)
        worst_c = max(worst_c, np.max(np.abs(C - ref)) / np.sqrt(n))
        worst_r = max(worst_r, np.max(np.abs(R - refr)) / np.sqrt(n))
    report("FFT (complex), 15 lengths 1-65536", worst_c, 1e-12, "vs numpy.fft.fft; error / sqrt(N)")
    report("rFFT (real input)", worst_r, 1e-12, "vs numpy.fft.rfft; error / sqrt(N)")


def check_eig():
    worst_s, worst_g = 0.0, 0.0
    for n in [2, 5, 20, 60]:
        i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
        A = np.sin(i + 2 * j) + np.sin(j + 2 * i) + n * np.eye(n)
        M = 1 / (1 + np.abs(i - j)) + np.eye(n)
        rows = [l.split() for l in run("eig", n).splitlines()]
        S = np.array([float(b) for a, b in rows if a == "S"])
        G = np.array([float(b) for a, b in rows if a == "G"])
        sc = np.max(np.abs(eigh(A, eigvals_only=True)))
        worst_s = max(worst_s, np.max(np.abs(S - eigh(A, eigvals_only=True))) / sc)
        refg = eigh(A, M, eigvals_only=True)
        worst_g = max(worst_g, np.max(np.abs(G - refg)) / np.max(np.abs(refg)))
    report("Symmetric eigenvalues (Jacobi), n up to 60", worst_s, 1e-13, "vs scipy.linalg.eigh")
    report("Generalized eigenvalues K v = l M v", worst_g, 1e-13, "vs scipy.linalg.eigh(A, M)")


# ---- Oscillators ------------------------------------------------------------------
def check_oscillators():
    m, K = 0.5, 200.0
    cases = {"undamped": (0.0, 0.01, 0.3, 0, 0), "underdamped": (2.0, 0.01, 0.3, 0, 0),
             "critical": (20.0, 0.01, 0.3, 0, 0), "overdamped": (60.0, 0.01, 0.3, 0, 0),
             "driven": (2.0, 0.01, 0.3, 3.0, 13.0), "resonance": (0.0, 0.0, 0.1, 3.0, 20.0)}
    raw = [l.split() for l in run("osc").splitlines()]
    for name, (R, x0, v0, F, w) in cases.items():
        rows = np.array([[float(t) for t in r[1:]] for r in raw if r[0] == name])
        t = rows[:, 0]
        sol = integrate.solve_ivp(lambda tt, y: [y[1], (F * np.cos(w * tt) - R * y[1] - K * y[0]) / m],
                                  (0, t[-1]), [x0, v0], t_eval=t, rtol=1e-12, atol=1e-15, method="DOP853")
        ex = np.max(np.abs(rows[:, 1] - sol.y[0])) / np.max(np.abs(sol.y[0]))
        ev = np.max(np.abs(rows[:, 2] - sol.y[1])) / np.max(np.abs(sol.y[1]))
        report(f"Oscillator, {name}", max(ex, ev), 1e-8, "x and v vs solve_ivp, relative to peak")


# ---- Timoshenko bars: independent finite-element model -----------------------------
def check_bars():
    nu, E, rho = 0.3, 2.0e11, 7850.0
    kp = 10 * (1 + nu) / (12 + 11 * nu)  # rectangle
    for s_label, L, t in [("slender, s=140 (glockenspiel bar)", 0.081, 0.002), ("thick, s=10", 0.1, 0.1 / 10 * np.sqrt(12))]:
        b = 0.02
        A, I = b * t, b * t ** 3 / 12
        w_max = 25 * (22.4 / (L / np.sqrt(I / A))) * np.sqrt(E / rho) / L  # ~25x the first free-free mode
        for left, right in ["FF", "CF", "CC", "HH", "FS", "CH", "SS", "HS"]:
            lib = np.array([float(l) for l in run("bar", L, A, I, E, nu, rho, kp, left, right, w_max).split()])
            n = len(lib) + 3
            # Mesh: fine enough for the highest mode, coarse enough to stay clear of roundoff (in a
            # slender bar shear stiffness dwarfs bending stiffness and very fine meshes are
            # ill-conditioned: refining past ~1000 elements made the s=140 reference *worse*).
            n_el = max(250, 40 * n)
            w1 = timoshenko_fem(L, A, I, E, nu, rho, kp, left, right, n_el, n)
            w2 = timoshenko_fem(L, A, I, E, nu, rho, kp, left, right, 2 * n_el, n)
            ref = (4 * w2 - w1) / 3  # Richardson extrapolation: the FEM error falls as h^2
            ref_in = ref[ref <= w_max * (1 - 1e-6)]
            count_ok = len(ref_in) == len(lib)
            k = min(len(ref_in), len(lib))
            err = np.max(np.abs(lib[:k] - ref_in[:k]) / ref_in[:k]) if k else np.inf
            report(f"Bar {left}-{right}, {s_label}", err if count_ok else np.inf, 1e-6,
                   f"{len(lib)} modes (FEM finds {len(ref_in)})")


# ---- Plates --------------------------------------------------------------------------
def check_plates():
    worst_root, count_ok, n_roots = 0.0, True, 0
    for bc in "CSF":
        for nu in (0.28, 1 / 3):
            for m in range(6):
                lib = [float(x) for x in run("plate", bc, nu, m, 20).split()]
                ref = plates_ref.roots(bc, nu, m, 20)
                count_ok &= len(lib) == len(ref)
                n_roots += len(ref)
                if lib and len(lib) == len(ref):
                    worst_root = max(worst_root, max(abs(a - b) / b for a, b in zip(lib, ref)))
    report("Circular plate frequencies (clamped, simply supported, free)", worst_root if count_ok else np.inf, 1e-11,
           f"{n_roots} roots, m 0-5, two Poisson ratios, vs Leissa's equations in scipy")

    # The Rayleigh quotient (strain / kinetic energy) of each shape must be lambda^4 exactly. It catches a
    # wrong edge condition -- the free edge's Kirchhoff shear above all -- which the roots alone cannot.
    worst_rq, worst_shape, worst_mass = 0.0, 0.0, 0.0
    for bc in "CSF":
        for m, n in [(0, 1), (1, 1), (2, 1), (0, 2), (3, 2)]:
            out = run("plateshape", bc, 0.3, m, n).splitlines()
            head = out[0].split()
            l, mass = float(head[1]), float(head[3])
            rq, den = plates_ref.rayleigh_lambda4(bc, 0.3, m, l)
            worst_rq = max(worst_rq, abs(rq / l ** 4 - 1))
            W, _, _ = plates_ref.shape(bc, 0.3, m, l)
            pts = np.array([[float(t) for t in s.split()[1:]] for s in out[1:]])
            r, w_lib, w_model = pts.T
            k = np.argmax(np.abs(w_lib))
            scale = w_lib[k] / W(r[k])
            worst_shape = max(worst_shape, np.max(np.abs(w_lib - scale * np.array([W(x) for x in r]))) / np.max(np.abs(w_lib)))
            worst_shape = max(worst_shape, np.max(np.abs(w_model - w_lib)) / np.max(np.abs(w_lib)))
            ref_mass = scale ** 2 * den * (2 * np.pi if m == 0 else np.pi)
            worst_mass = max(worst_mass, abs(mass / ref_mass - 1))
    report("Plate shapes: Rayleigh quotient = lambda^4", worst_rq, 1e-9, "15 modes, all three edges, energy integrals by scipy quad")
    report("Plate shapes vs scipy", worst_shape, 1e-10, "radial shape and the ModalModel's shape on a grid")
    report("Plate modal masses", worst_mass, 1e-10, "vs scipy quad of rho h W^2 over the disc")


# ---- Stiff string and bar statics -------------------------------------------------------
def check_stiff_string():
    lib = np.array([float(x) for x in run("stiff", 20000).split()])[:30]
    L, mu, T, r, E = 0.62, 3.93e-3 / 0.62, 670.0, 5e-4, 2.02e11
    EI = E * np.pi * r ** 4 / 4
    # 400 / 800 elements: past that, roundoff in the reference grows (1e-9 here, 3e-7 at 1600 / 3200)
    w1 = stiff_string_fem(L, mu, T, EI, 400, 30)
    w2 = stiff_string_fem(L, mu, T, EI, 800, 30)
    ref = (16 * w2 - w1) / 15  # Hermite elements: frequency error falls as h^4
    report("Stiff (piano) string, 30 partials", np.max(np.abs(lib - ref) / ref), 1e-8,
           "Chaigne-Askenfelt C4 vs Hermite-element beam under tension")


def check_bar_statics():
    worst = 0.0
    for L, t in [(0.1, 0.002), (0.1, 0.1 / 10 * np.sqrt(12))]:
        b = 0.02
        A, I = b * t, b * t ** 3 / 12
        kp = 10 * 1.3 / (12 + 11 * 0.3)
        for left, right in ["CF", "HH", "CC", "CH", "CS", "HS"]:
            for x, xi in [(0.03, 0.08), (0.05, 0.05), (0.08, 0.02)]:
                lib = float(run("barstatic", L, A, I, 2e11, 0.3, kp, left, right, x, xi))
                # moderate meshes: finer ones are ill-conditioned for the slender bar, and the reference
                # itself gets worse (hinged-sliding, s = 140: 2e-8 at 250/500 elements, 1e-7 at 500/1000)
                g1 = timoshenko_static(L, A, I, 2e11, 0.3, kp, left, right, 250, x, xi)
                g2 = timoshenko_static(L, A, I, 2e11, 0.3, kp, left, right, 500, x, xi)
                ref = (4 * g2 - g1) / 3
                worst = max(worst, abs(lib / ref - 1))
    report("Bar static compliance (Timoshenko)", worst, 5e-8, "6 end conditions x 3 point pairs x 2 thicknesses vs FEM static solve")


# ---- PlayString time stepping ------------------------------------------------------
def check_string():
    """The Instrument's output for a plucked string part against the exact solution of each mode,
    q_n(t) = q_n(0) e^(-a t) (cos w_d t + (a / w_d) sin w_d t), released from rest. The pluck is the
    static shape under a point force, scaled to height h over the modes kept."""
    out = run("string").splitlines()
    hdr = dict(kv.split("=") for kv in out[0].split()[1:])
    L, x0, h, xl, dt = (float(hdr[k]) for k in ("L", "x0", "h", "xl", "dt"))
    modes = np.array([[float(t) for t in l.split()[1:]] for l in out if l.startswith("mode")])
    ys = np.array([[float(t) for t in l.split()[1:]] for l in out if l.startswith("y ")])
    n, w, a, m = modes.T
    k = n * np.pi
    phi0, phil = np.sin(k * x0 / L), np.sin(k * xl / L)
    F = h / np.sum(phi0 ** 2 / (m * w ** 2))
    q0 = phi0 * F / (m * w ** 2)
    wd = np.sqrt(w ** 2 - a ** 2)
    t = ys[:, 0] * dt
    exact = (q0 * phil * np.exp(-np.outer(t, a))
             * (np.cos(np.outer(t, wd)) + (a / wd) * np.sin(np.outer(t, wd)))).sum(axis=1)
    err = np.max(np.abs(ys[:, 1] - exact)) / np.max(np.abs(exact))
    report("Plucked string part vs exact modal solution", err, 1e-12, f"{len(t)} samples, {len(n)} modes")


print("| Check | Worst error | Tolerance | Result | Notes |")
print("|---|---|---|---|---|")
lines_out += ["| Check | Worst error | Tolerance | Result | Notes |", "|---|---|---|---|---|"]
check_bessel()
check_zeros()
check_modified_bessel_struve()
check_fft()
check_eig()
check_oscillators()
check_bars()
check_bar_statics()
check_plates()
check_stiff_string()
check_string()
print("\nALL PASS" if all_pass else "\nSOME CHECKS FAILED")
if REPORT:
    with open(REPORT, "w") as f:
        f.write("\n".join(lines_out) + "\n")
sys.exit(0 if all_pass else 1)
