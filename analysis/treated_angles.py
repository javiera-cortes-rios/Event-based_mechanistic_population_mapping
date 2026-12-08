import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import loadmat
from scipy.spatial import cKDTree
from scipy.sparse.linalg import LinearOperator, eigsh

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'data')
ANG = -np.linspace(0.0, 2.0 * np.pi, 100000)
F_LOTES = 20


def znorm(A):
    Uc = np.asarray(A, float) - np.asarray(A, float).mean(1, keepdims=True)
    return Uc / np.linalg.norm(Uc, axis=1, keepdims=True)


def d2(Za, Zb):
    G = Za @ Zb.T
    np.abs(G, out=G)
    np.subtract(1.0, G, out=G)
    G *= 0.5
    np.multiply(G, G, out=G)
    return G


def escalar(D0, Dx=None, Dbb=None):
    n0 = D0.shape[0]
    N = n0 + (0 if Dx is None else Dx.shape[0])

    def mv(v):
        v = np.asarray(v, float).ravel()
        w = v - v.mean()
        u = np.empty(N)
        if Dx is None:
            u[:] = D0 @ w
        else:
            u[:n0] = D0 @ w[:n0] + Dx.T @ w[n0:]
            u[n0:] = Dx @ w[:n0] + Dbb @ w[n0:]
        u -= u.mean()
        return -0.5 * u

    lam, V = eigsh(LinearOperator((N, N), matvec=mv, dtype=float), k=2, which='LA', tol=1e-11, v0=np.cos(np.arange(N) * 0.37) + 0.1, ncv=24)
    o = np.argsort(lam)[::-1]
    Y = V[:, o] * np.sqrt(lam[o])
    for k in range(2):
        Y[:, k] *= np.sign(Y[np.argmax(np.abs(Y[:, k])), k])
    return Y


def pratt(XY):
    c = XY.mean(0)
    X, Yv = XY[:, 0] - c[0], XY[:, 1] - c[1]
    Zv = X * X + Yv * Yv
    Mxy, Mxx, Myy, Mxz, Myz, Mzz = (X * Yv).mean(), (X * X).mean(), (Yv * Yv).mean(), (X * Zv).mean(), (Yv * Zv).mean(), (Zv * Zv).mean()
    Mz = Mxx + Myy
    Cov = Mxx * Myy - Mxy * Mxy
    A2 = 4 * Cov - 3 * Mz * Mz - Mzz
    A1 = Mzz * Mz + 4 * Cov * Mz - Mxz * Mxz - Myz * Myz - Mz * Mz * Mz
    A0 = Mxz * Mxz * Myy + Myz * Myz * Mxx - Mzz * Cov - 2 * Mxz * Myz * Mxy + Mz * Mz * Cov
    A22 = A2 + A2
    xnew, ynew = 0.0, 1e20
    for _ in range(20):
        ynew = A0 + xnew * (A1 + xnew * (A2 + 4.0 * xnew * xnew))
        Dy = A1 + xnew * (A22 + 16 * xnew * xnew)
        xold = xnew
        xnew = xold - ynew / Dy
        if abs((xnew - xold) / xnew) < 1e-12:
            break
    DET = xnew * xnew - xnew * Mz + Cov
    cen = np.array([Mxz * (Myy - xnew) - Myz * Mxy, Myz * (Mxx - xnew) - Mxz * Mxy]) / DET / 2
    return cen[0] + c[0], cen[1] + c[1], float(np.sqrt(cen @ cen + Mz + 2 * xnew))


TOL_COSTURA = 1e-3


def angulo(XY, ang=None):
    # Adapted from CircularFitMapping.m of Gaglia et al. 2022 (https://www.synapse.org/Synapse:syn26532595) so that the -pi error does not occur.
    x0, y0, rad = pratt(XY)
    if ang is None:
        _, idx = cKDTree(np.column_stack([rad * np.cos(ANG) + x0, rad * np.sin(ANG) + y0])).query(XY, k=2)
        ang = 0.5 * (ANG[idx[:, 0]] + ANG[idx[:, 1]])
    pol = np.arctan2(XY[:, 1] - y0, XY[:, 0] - x0)
    pol = np.where(pol > 0.0, pol - 2.0 * np.pi, pol)
    lejos = np.abs((np.asarray(ang, float) - pol + np.pi) % (2.0 * np.pi) - np.pi) > TOL_COSTURA
    return np.where(lejos, pol, ang), np.where(lejos)[0]


def main():
    nombres = ['CMD_data_occ', 'CMD_data_occ_p', 'CMD_data_occ_n']
    S = {24: loadmat(os.path.join(RAW, 'workspaceCMDembedding_rng100.mat'), squeeze_me=True, variable_names=nombres),
         48: loadmat(os.path.join(RAW, 'workspaceCMDembedding_rng100_48h.mat'), squeeze_me=True, variable_names=nombres)}
    Z0 = znorm(np.asarray(S[24]['CMD_data_occ'], float))
    n0 = Z0.shape[0]
    D0 = np.empty((n0, n0))
    for i in range(0, n0, 1500):
        D0[i:i + 1500] = d2(Z0[i:i + 1500], Z0)
    Yu = escalar(D0)
    guardar = {}
    n_mov = 0
    for placa, nm, cond in ((24, 'n', 'nocodazole'), (24, 'p', 'palbociclib'), (48, 'n', 'nocodazole'), (48, 'p', 'palbociclib')):
        A = np.asarray(S[placa]['CMD_data_occ_%s' % nm], float)
        m = A.shape[0] // F_LOTES
        ang = np.empty(A.shape[0])
        for e in range(F_LOTES):
            sl = slice(m * e, m * (e + 1))
            Zb = znorm(A[sl])
            Yb = escalar(D0, d2(Zb, Z0), d2(Zb, Zb))
            signo = [np.sign(np.corrcoef(Yu[:, k], Yb[:n0, k])[0, 1]) for k in range(2)]
            XYb = Yb * signo
            a_b, movidas = angulo(XYb)
            ang[sl] = a_b[n0:]
            n_mov += int((movidas >= n0).sum())
        guardar['angulo_%s_%d' % (cond, placa)] = ang
    print('treated cells that take their polar angle (angulo): %d of %d' % (n_mov, sum(v.size for v in guardar.values())))
    np.savez_compressed(os.path.join(ROOT, 'results', 'treated_angles.npz'), **guardar)


if __name__ == '__main__':
    main()
