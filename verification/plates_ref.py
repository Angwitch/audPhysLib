"""Independent reference for circular plates: Leissa's closed-form frequency equations written with
scipy.special (jv, iv and their derivatives jvp, ivp), and the Rayleigh quotient of the resulting shapes.
Shares no code with the library (which builds one determinant from edge operators)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive, ivp, jv, jvp


def equation(bc, nu, m, l):
    """Leissa, Vibration of Plates, eqs. (2.4), (2.7), (2.12); I scaled by e^-l"""
    J, J1, I, I1 = jv(m, l), jv(m + 1, l), ive(m, l), ive(m + 1, l)
    if bc == "C":
        return J * I1 + I * J1
    if bc == "S":
        return J1 * I + I1 * J - 2 * l / (1 - nu) * J * I
    Jp, Ip = jvp(m, l), ivp(m, l) * np.exp(-l)
    AJ = l * l * J + (1 - nu) * (l * Jp - m * m * J)
    AI = l * l * I - (1 - nu) * (l * Ip - m * m * I)
    BJ = l ** 3 * Jp + (1 - nu) * m * m * (l * Jp - J)
    BI = l ** 3 * Ip - (1 - nu) * m * m * (l * Ip - I)
    return AJ * BI - BJ * AI


def roots(bc, nu, m, lmax):
    xs = np.arange(max(0.2, 0.9 * m), lmax, 0.01)
    fs = [equation(bc, nu, m, x) for x in xs]
    return [brentq(lambda x: equation(bc, nu, m, x), xs[i], xs[i + 1], xtol=1e-15)
            for i in range(len(xs) - 1) if fs[i] * fs[i + 1] < 0]


def shape(bc, nu, m, l):
    """W(r) = A J_m(l r) + B I_m(l r), a = 1, from the first edge condition; returns W, W', W''."""
    J, I = jv(m, l), ive(m, l) * np.exp(l)   # unscaled I is fine for l < ~40
    if bc in ("C", "S"):                     # W(1) = 0
        A, B = I, -J
    else:                                    # free: M_r(1) = 0;  M_J = -AJ, M_I = AI  =>  A = AI, B = AJ
        Jp, Ip = jvp(m, l), ivp(m, l)
        A = l * l * I - (1 - nu) * (l * Ip - m * m * I)
        B = l * l * J + (1 - nu) * (l * Jp - m * m * J)
    W = lambda r: A * jv(m, l * r) + B * ive(m, l * r) * np.exp(l * r)
    W1 = lambda r: l * (A * jvp(m, l * r) + B * ivp(m, l * r))
    W2 = lambda r: l * l * (A * jvp(m, l * r, 2) + B * ivp(m, l * r, 2))
    return W, W1, W2


def rayleigh_lambda4(bc, nu, m, l):
    """Strain energy / kinetic energy of the mode (D = rho h = a = 1): equals lambda^4 for a true mode."""
    W, W1, W2 = shape(bc, nu, m, l)
    def strain(r):
        lap = W2(r) + W1(r) / r - m * m * W(r) / (r * r)
        inner = W1(r) / r - m * m * W(r) / (r * r)
        twist = m * (W1(r) / r - W(r) / (r * r))
        return (lap * lap - 2 * (1 - nu) * (W2(r) * inner - twist * twist)) * r
    num = quad(strain, 0, 1, limit=400, epsabs=0, epsrel=1e-13)[0]
    den = quad(lambda r: W(r) ** 2 * r, 0, 1, limit=400, epsabs=0, epsrel=1e-13)[0]
    return num / den, den
