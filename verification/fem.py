"""Independent Timoshenko-beam finite-element model, used as a reference by the verification scripts."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def timoshenko_fem(L, A, I, E, nu, rho, kp, left, right, n_el, n_modes):
    """Two-node Timoshenko elements (linear w and psi, one-point shear integration to avoid
    locking). Returns the lowest n_modes non-rigid angular frequencies."""
    G = E / (2 * (1 + nu))
    le = L / n_el
    n_dof = 2 * (n_el + 1)  # (w, psi) per node
    Kb = E * I / le * np.array([[0, 0, 0, 0], [0, 1, 0, -1], [0, 0, 0, 0], [0, -1, 0, 1]])
    Bs = np.array([-1 / le, -0.5, 1 / le, -0.5])  # shear strain w' - psi at the element midpoint
    Ke = Kb + kp * G * A * le * np.outer(Bs, Bs)
    Mc = le / 6 * np.array([[2, 1], [1, 2]])
    Me = np.zeros((4, 4))
    Me[np.ix_([0, 2], [0, 2])] = rho * A * Mc
    Me[np.ix_([1, 3], [1, 3])] = rho * I * Mc
    rows, cols, kv, mv = [], [], [], []
    for e in range(n_el):
        idx = np.arange(2 * e, 2 * e + 4)
        r, c = np.meshgrid(idx, idx, indexing="ij")
        rows += list(r.ravel()); cols += list(c.ravel()); kv += list(Ke.ravel()); mv += list(Me.ravel())
    Kg = sparse.csc_matrix((kv, (rows, cols)), shape=(n_dof, n_dof))
    Mg = sparse.csc_matrix((mv, (rows, cols)), shape=(n_dof, n_dof))
    fixed = {"F": [], "C": [0, 1], "H": [0], "S": [1]}  # constrained (w=0, psi=0) per end
    drop = set(fixed[left]) | {n_dof - 2 + i for i in fixed[right]}
    keep = np.array([i for i in range(n_dof) if i not in drop])
    Kg, Mg = Kg[keep][:, keep], Mg[keep][:, keep]
    w_ref = np.sqrt(E / rho) / L
    vals = eigsh(Kg, k=n_modes + 2, M=Mg, sigma=-1e-2 * w_ref ** 2, which="LM", return_eigenvectors=False)
    w = np.sqrt(np.abs(np.sort(vals)))
    return w[w > 1e-3 * w_ref][:n_modes]  # drop rigid-body modes (numerically ~0)


def _timoshenko_matrices(L, A, I, E, nu, rho, kp, n_el):
    G = E / (2 * (1 + nu))
    le = L / n_el
    n_dof = 2 * (n_el + 1)
    Kb = E * I / le * np.array([[0, 0, 0, 0], [0, 1, 0, -1], [0, 0, 0, 0], [0, -1, 0, 1]])
    Bs = np.array([-1 / le, -0.5, 1 / le, -0.5])
    Ke = Kb + kp * G * A * le * np.outer(Bs, Bs)
    rows, cols, kv = [], [], []
    for e in range(n_el):
        idx = np.arange(2 * e, 2 * e + 4)
        r, c = np.meshgrid(idx, idx, indexing="ij")
        rows += list(r.ravel()); cols += list(c.ravel()); kv += list(Ke.ravel())
    return sparse.csc_matrix((kv, (rows, cols)), shape=(n_dof, n_dof)), n_dof


def timoshenko_static(L, A, I, E, nu, kp, left, right, n_el, x, xi):
    """Deflection at x under a unit force at xi (both must fall on nodes), same elements as above."""
    from scipy.sparse.linalg import spsolve
    K, n_dof = _timoshenko_matrices(L, A, I, E, nu, 1.0, kp, n_el)
    fixed = {"F": [], "C": [0, 1], "H": [0], "S": [1]}
    drop = set(fixed[left]) | {n_dof - 2 + i for i in fixed[right]}
    keep = np.array([i for i in range(n_dof) if i not in drop])
    f = np.zeros(n_dof)
    f[2 * int(round(xi / L * n_el))] = 1.0
    u = np.zeros(n_dof)
    u[keep] = spsolve(K[keep][:, keep].tocsc(), f[keep])
    return u[2 * int(round(x / L * n_el))]


def stiff_string_fem(L, mu, T, EI, n_el, n_modes):
    """Euler-Bernoulli beam under tension, Hermite cubic elements, pinned ends (y = 0; y'' = 0 is
    natural). Returns the lowest n_modes angular frequencies."""
    l = L / n_el
    Kb = EI / l ** 3 * np.array([[12, 6 * l, -12, 6 * l], [6 * l, 4 * l * l, -6 * l, 2 * l * l],
                                 [-12, -6 * l, 12, -6 * l], [6 * l, 2 * l * l, -6 * l, 4 * l * l]])
    Kg = T / (30 * l) * np.array([[36, 3 * l, -36, 3 * l], [3 * l, 4 * l * l, -3 * l, -l * l],
                                  [-36, -3 * l, 36, -3 * l], [3 * l, -l * l, -3 * l, 4 * l * l]])
    Me = mu * l / 420 * np.array([[156, 22 * l, 54, -13 * l], [22 * l, 4 * l * l, 13 * l, -3 * l * l],
                                  [54, 13 * l, 156, -22 * l], [-13 * l, -3 * l * l, -22 * l, 4 * l * l]])
    Ke = Kb + Kg
    n_dof = 2 * (n_el + 1)
    rows, cols, kv, mv = [], [], [], []
    for e in range(n_el):
        idx = np.arange(2 * e, 2 * e + 4)
        r, c = np.meshgrid(idx, idx, indexing="ij")
        rows += list(r.ravel()); cols += list(c.ravel()); kv += list(Ke.ravel()); mv += list(Me.ravel())
    K = sparse.csc_matrix((kv, (rows, cols)), shape=(n_dof, n_dof))
    M = sparse.csc_matrix((mv, (rows, cols)), shape=(n_dof, n_dof))
    keep = np.array([i for i in range(n_dof) if i not in (0, n_dof - 2)])
    K, M = K[keep][:, keep], M[keep][:, keep]
    vals = eigsh(K, k=n_modes, M=M, sigma=0.0, which="LM", return_eigenvectors=False)
    return np.sqrt(np.sort(vals))
