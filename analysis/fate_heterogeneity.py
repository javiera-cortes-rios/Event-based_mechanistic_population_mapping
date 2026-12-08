import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import savemat

import population_model as model
from population_model import ev, routes, TWO_PI


def palbo_ind(M, R, hor):
    E = M.E
    tds, th = E['tds'], E['th']
    q = M.Um[R]
    out = np.zeros((3,) + tds.shape[:2])
    for kk in np.where(q > 1e-9)[0]:
        Tm = TWO_PI * M.rho[kk] * hor / 24.0
        n, nxt = ev._siguiente(tds, Tm)
        cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
        out[0] += q[kk] * ((n == 0) & (cls == 0))
        out[1] += q[kk] * ((n >= 1) & (cls == 0))
        out[2] += q[kk] * (cls > 0)
    return out


def noco_ind(M, R, hd, hor, H=None):
    F, A = M.F, M.A
    tM, copio, a0 = F['tM'], F['copio'], F['a0']
    q = M.Um[R]
    Sv = routes.supervivencia(*hd)
    if H is not None:
        Sv = (np.arange(routes.NS) * routes.DS < H).astype(float)
    dG2, dC = A[2] - A[1], A[1] - A[0]
    out = np.zeros((4,) + tM.shape)
    for kk in np.where(q > 1e-9)[0]:
        Tm = TWO_PI * M.rho[kk] * hor / 24.0
        lleg = tM <= Tm
        s_h = np.where(lleg, (Tm - np.where(lleg, tM, 0.0)) * 24.0 / (TWO_PI * M.rho[kk]), 0.0)
        ret = np.where(lleg, Sv[np.clip((s_h / routes.DS).astype(int), 0, routes.NS - 1)], 0.0)
        r_m = np.where(lleg, 0.0, (tM - Tm) / TWO_PI)
        nr = ~lleg
        nunca = nr & ~np.isfinite(r_m)
        fase = a0[:, None] + Tm / TWO_PI
        g1 = (nr & np.isfinite(r_m) & (r_m > dG2 + dC)) | (nunca & ~copio)
        n4 = nunca & copio & (fase >= A[2])
        out[0] += q[kk] * g1
        out[1] += q[kk] * ret
        out[2] += q[kk] * (np.where(lleg, 1.0 - ret, 0.0) + n4)
        out[3] += q[kk] * (nr & ~g1 & ~n4)
    return out


def cinco(Y):
    Z = np.zeros((5,) + Y.shape[1:])
    Z[[0, 3, 4, 2]] = Y
    return Z


def descomponer(Y, w, p):
    pc = np.einsum('cij,i,j->c', Y, w, p)
    Ei, Ej = np.einsum('cij,j->ci', Y, p), np.einsum('cij,i->cj', Y, w)
    tot = float((pc * (1.0 - pc)).sum())
    v_i = float((np.einsum('ci,i->c', Ei ** 2, w) - pc ** 2).sum())
    v_j = float((np.einsum('cj,j->c', Ej ** 2, p) - pc ** 2).sum())
    v_ij = float((np.einsum('cij,i,j->c', Y ** 2, w, p) - pc ** 2).sum())
    return dict(fase=v_i / tot, sensibilidad=v_j / tot, combinacion=(v_ij - v_i - v_j) / tot, azar=(tot - v_ij) / tot, destinos=pc.tolist())


def main():
    v = model.FINAL
    var = model.VARIANTES[v]
    Dt = model.datos(var)
    arr = np.load(model.ruta(v, 'plan') + '.npz')
    res, mat = {}, dict(A=Dt['A'])
    for tag, d in ((model.TAGP, 'p'), (model.TAGN, 'n')):
        M = model.Modelo(tag, var, Dt)
        a0 = M.E['a0'] if d == 'p' else M.F['a0']
        w = M.E['w0'] if d == 'p' else M.F['w0']
        o = np.argsort(a0)
        _, R, ip, ih = (int(x) for x in arr['P|' + tag][0])
        p = M.Pz[ip]
        res[tag] = {}
        for hor in (24, 48):
            Y = palbo_ind(M, R, hor) if d == 'p' else noco_ind(M, R, M.holds[ih], hor)
            res[tag][str(hor)] = descomponer(Y, w, p)
            if d == 'n':
                Hs = np.arange(0.0, 40.01, 0.5)
                mat['n_%d_mapa_espera' % hor] = cinco(np.stack([np.einsum('cij,j->ci', noco_ind(M, R, M.holds[ih], hor, H=h), p)[:, o] for h in Hs], 2))
                mat['n_espera_h'] = Hs
        mat['%s_fase' % d] = a0[o]
        if d == 'p':
            mat['p_z'], mat['p_pz'] = M.E['z'], p
        else:
            Sv = routes.supervivencia(*M.holds[ih])
            mat['n_espera_dens'] = np.maximum(-np.diff(np.concatenate([[1.0], Sv])), 0.0) / routes.DS
            mat['n_espera_t'] = np.arange(routes.NS) * routes.DS
    with open(os.path.join(model.DOCS, 'fate_heterogeneity.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    savemat(os.path.join(model.DOCS, 'fate_heterogeneity.mat'), mat)


if __name__ == '__main__':
    main()
