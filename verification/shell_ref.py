"""Reference for curved fem::Plate: thin shells of revolution (Love-Kirchhoff, Sanders), no finite elements.

The wall is a profile (r(s), z(s)), s = arc length. With n waves round the axis the displacement is
u(s) cos(n t) along the profile, v(s) sin(n t) round the axis, w(s) cos(n t) along the normal (-z', r');
u, v, w are Legendre series, and the modes come from the strain and kinetic energies (Rayleigh-Ritz).
Usage: python3 shell_ref.py      prints the lowest frequencies [Hz] of the shells in tests/test_fem.cpp
"""
import numpy as np
from numpy.polynomial import legendre as L
from scipy.linalg import eigh, null_space

def modes(r, z, t0, t1, h, E, nu, rho, n, clamp0=False, N=22, G=70, keep=4):
    """r, z: functions of a parameter t in [t0, t1] returning (value, 1st, 2nd derivative)."""
    x, wq = L.leggauss(G); J = (t1 - t0) / 2; t = t0 + J * (x + 1)
    R, R1, R2 = r(t); Z, Z1, Z2 = z(t)
    sp = np.hypot(R1, Z1); rs, zs = R1 / sp, Z1 / sp            # unit tangent; d/ds = (1/sp) d/dt
    kap = (R1 * Z2 - Z1 * R2) / sp**3; nr = -zs                 # profile curvature; radial part of normal
    P  = np.stack([L.legval(x, np.eye(N)[i]) for i in range(N)], 1)
    D1 = np.stack([L.legval(x, L.legder(np.eye(N)[i])) for i in range(N)], 1) / J
    D2 = np.stack([L.legval(x, L.legder(np.eye(N)[i], 2)) for i in range(N)], 1) / J**2
    spt = (R1 * R2 + Z1 * Z2) / sp
    c = lambda a: a[:, None]
    d = D1 / c(sp); dd = D2 / c(sp**2) - D1 * c(spt / sp**3)
    kd = np.gradient(kap, t, edge_order=2) / sp if np.ptp(kap) > 1e-9 * (1 + abs(kap).max()) else 0 * kap
    nrd = -kap * rs                                             # dn_r/ds
    O = 0 * P; q = 1 / R
    es = np.hstack([d, O, -c(kap) * P])
    et = np.hstack([c(rs * q) * P, c(n * q) * P, c(nr * q) * P])
    g  = np.hstack([-c(n * q) * P, d - c(rs * q) * P, O])
    bs = np.hstack([c(kap) * P, O, d])                          # turning about the ring (cos)
    bsd = np.hstack([c(kap) * d + c(kd) * P, O, dd])
    bt = np.hstack([O, -c(nr * q) * P, -c(n * q) * P])          # turning about the profile (sin)
    btd = np.hstack([O, -c(nr * q) * d - c(nrd * q - nr * rs * q * q) * P, -c(n * q) * d + c(n * rs * q * q) * P])
    ks = -bsd; kt = -(n * c(q) * bt + c(rs * q) * bs); k2 = -(btd - n * c(q) * bs - c(rs * q) * bt)
    # Sanders' term: turning by om within the surface mixes the two principal curvatures (without it a
    # rigid tilt would count as twisting)
    om = np.hstack([c(n * q) * P, d + c(rs * q) * P, O]) / 2
    k2 = k2 + c(nr * q + kap) * om
    W = c(wq * J * sp * R)
    C = E * h / (1 - nu**2); B = C * h * h / 12
    f = lambda a, b: a.T @ (W * b)
    K = C * (f(es, es) + f(et, et) + nu * (f(es, et) + f(et, es)) + (1 - nu) / 2 * f(g, g)) \
      + B * (f(ks, ks) + f(kt, kt) + nu * (f(ks, kt) + f(kt, ks)) + (1 - nu) / 2 * f(k2, k2))
    M = np.zeros_like(K)
    for i in range(3): M[i*N:(i+1)*N, i*N:(i+1)*N] = rho * h * f(P, P)
    if clamp0:                                                  # u = v = w = 0 and w' = 0 at t0
        e = (-1.0) ** np.arange(N); e1 = np.array([L.legval(-1, L.legder(np.eye(N)[i])) for i in range(N)])
        A = np.zeros((4, 3 * N)); A[0, :N] = e; A[1, N:2*N] = e; A[2, 2*N:] = e; A[3, 2*N:] = e1
        Q = null_space(A); K, M = Q.T @ K @ Q, Q.T @ M @ Q
    lam = eigh(K, M, eigvals_only=True)
    hz = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
    return hz[hz > 1.0][:keep]

line = lambda a, b: (lambda t: (a + b * t, 0 * t + b, 0 * t))
SHELLS = {
    # bronze dome, z = 0.02 (1 - (r / 0.2)^2), 1 mm thick, centre hole of radius 0.03, both edges free
    "cymbal": dict(r=line(0, 1), z=lambda t: (0.02 * (1 - (t / 0.2)**2), -t, 0 * t - 1.0), t0=0.03, t1=0.2,
                   h=0.001, E=110e9, nu=0.34, rho=8700.0),
    # open tube, radius 0.05, length 0.06, 2 mm thick, nu = 0, both ends free
    "tube": dict(r=line(0.05, 0), z=line(0, -1), t0=0, t1=0.06, h=0.002, E=110e9, nu=0.0, rho=8700.0),
    # bell: radius 0.03 at the clamped top to 0.08 at the free lip, 0.1 deep, 3 mm thick
    "bell": dict(r=lambda t: (0.03 + 0.05 * t**2, 0.1 * t, 0 * t + 0.1), z=line(0, -0.1), t0=0, t1=1,
                 h=0.003, E=110e9, nu=0.34, rho=8700.0, clamp0=True),
}
if __name__ == "__main__":
    for name, s in SHELLS.items():
        print(name)
        for n in range(0, 7): print("  n =", n, np.round(modes(n=n, **s), 2), np.round(modes(n=n, N=16, **s), 2)[:2])
