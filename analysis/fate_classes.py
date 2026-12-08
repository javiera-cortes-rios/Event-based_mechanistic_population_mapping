import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import savemat

import population_model as model
from population_model import ev, TWO_PI
from fate_heterogeneity import noco_ind, cinco

HORAS = np.arange(0.0, 48.01, 1.0)


def palbo_clases(M, R, hor):
    E = M.E
    tds, th = E['tds'], E['th']
    q = M.Um[R]
    out = np.zeros((5,) + tds.shape[:2])
    for kk in np.where(q > 1e-9)[0]:
        Tm = TWO_PI * M.rho[kk] * hor / 24.0
        n, nxt = ev._siguiente(tds, Tm)
        cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
        out[0] += q[kk] * ((n == 0) & (cls == 0))
        out[1] += q[kk] * ((n >= 1) & (cls == 0))
        out[2] += q[kk] * ((cls == 1) | (cls == 2))
        out[3] += q[kk] * (cls == 3)
    return out


def por_grupo(X, a0, w, A):
    o = np.argsort(a0)
    a0s, ws, X = a0[o], w[o] / w.sum(), X[:, :, o]
    b = [0.0, A[0] / 2.0, A[0], A[1], 1.0]
    G, Gw = [], []
    for g in range(4):
        sel = (a0s >= b[g]) & ((a0s < b[g + 1]) if g < 3 else (a0s <= 1.0 + 1e-12))
        mg = np.einsum('hci,i->hc', X[:, :, sel], ws[sel])
        G.append(100 * (mg / mg.sum(1, keepdims=True)))
        Gw.append(100 * float(ws[sel].sum()))
    return np.array(G), np.array(Gw)


def main():
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    A = np.asarray(Dt['A'], float).ravel()
    plan = np.load(model.ruta(model.FINAL, 'plan') + '.npz')
    mat = dict(horas=HORAS)
    M = model.Modelo(model.TAGP, var, Dt)
    _, R, ip, _ = (int(x) for x in plan['P|' + model.TAGP][0])
    o = np.argsort(M.E['a0'])
    for hor in (24, 48):
        mat['p_%d_mapa' % hor] = palbo_clases(M, R, float(hor))[:, o, :]
    X = np.array([np.einsum('cij,j->ci', palbo_clases(M, R, float(h)), M.Pz[ip]) for h in HORAS])
    mat['p_GL'], mat['p_Gw'] = por_grupo(X, M.E['a0'], M.E['w0'], A)
    M = model.Modelo(model.TAGN, var, Dt)
    _, R, ip, ih = (int(x) for x in plan['P|' + model.TAGN][0])
    X = np.array([np.einsum('cij,j->ci', cinco(noco_ind(M, R, M.holds[ih], float(h))), M.Pz[ip]) for h in HORAS])
    mat['n_GL'], mat['n_Gw'] = por_grupo(X, M.F['a0'], M.F['w0'], A)
    savemat(os.path.join(model.DOCS, 'fate_classes.mat'), mat)


if __name__ == '__main__':
    main()
