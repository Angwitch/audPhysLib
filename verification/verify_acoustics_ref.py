"""Independent reference calculations shared by verify_acoustics.py and analyze_wavs.py"""
import numpy as np
from scipy import integrate
from scipy.special import jn_zeros, jv, struve

rho, c, eta, gamma, Pr = 1.2, 343.0, 1.5e-5, 1.4, 0.71


def transform(m, j, a, kap):
    """Hankel transform of J_m(j r / a) over the disc, by quadrature"""
    return integrate.quad(lambda r: jv(m, j * r / a) * jv(m, kap * r) * r, 0, a, limit=200, epsabs=1e-14)[0]


def membrane_R(m, n, a, f):
    j = jn_zeros(m, n)[-1]
    w = 2 * np.pi * f
    k = w / c
    # far-field pressure per unit modal velocity, at distance r, angle th, azimuth ph:
    #   p = j w rho e^{-jkr} / (2 pi r) * 2 pi j^m cos(m ph) H(k sin th)   ->  |p| r = w rho |H| |cos m ph|
    # power = int |p|^2 / (2 rho c) r^2 sin th dth dph ; R = 2 power (unit velocity amplitude)
    cm = 2 * np.pi if m == 0 else np.pi  # integral of cos^2(m ph) over 0..2pi
    P = integrate.quad(lambda th: (w * rho * transform(m, j, a, k * np.sin(th))) ** 2 / (2 * rho * c) * np.sin(th),
                       0, np.pi / 2, limit=200, epsabs=0)[0] * cm
    return 2 * P


def membrane_X(m, n, a, f):
    j = jn_zeros(m, n)[-1]
    w = 2 * np.pi * f
    k = w / c
    cm = 2 * np.pi if m == 0 else np.pi
    h = lambda kap: transform(m, j, a, kap)
    # kappa = k cosh u removes the square-root singularity at kappa = k; integrate far enough out
    top = (j + 60.0 * np.pi) / a
    umax = np.arccosh(top / k)
    pieces = np.linspace(0, umax, 120)
    X = 0.0
    for u0, u1 in zip(pieces[:-1], pieces[1:]):
        X += integrate.quad(lambda u: h(k * np.cosh(u)) ** 2 * k * np.cosh(u), u0, u1, limit=100, epsabs=0)[0]
    # beyond: h^2 averages a alpha^2 J_{m+1}(j)^2 / (pi kappa^5) (as in the library; < 1e-6 of the total)
    al = j / a
    X += a * al ** 2 * jv(m + 1, j) ** 2 / np.pi / (4 * top ** 4)
    return rho * w * cm * X


def Zin(L, a, end, f):
    w = 2 * np.pi * f
    S = np.pi * a * a
    Z0 = rho * c / S
    al = np.sqrt(w * eta / 2) / (a * c) * (1 + (gamma - 1) / np.sqrt(Pr))
    k = w / c + al - 1j * al
    ka = w / c * a
    if end == "C":
        return -1j * Z0 / np.tan(k * L), 0.0 * w
    if end == "U":
        ZL = Z0 * (ka ** 2 / 4 + 1j * 0.6133 * ka)
    else:
        x = 2 * ka
        ZL = Z0 * ((1 - 2 * jv(1, x) / x) + 1j * 2 * struve(1, x) / x)
    Zi = Z0 * (ZL * np.cos(k * L) + 1j * Z0 * np.sin(k * L)) / (Z0 * np.cos(k * L) + 1j * ZL * np.sin(k * L))
    U = 1 / (np.cos(k * L) + 1j * ZL / Z0 * np.sin(k * L))
    return Zi, U


