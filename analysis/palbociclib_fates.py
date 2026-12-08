import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.special import ndtr

import population_model as model
from population_model import ev, TWO_PI


def nodos_umbral(E):
    z = np.asarray(E['z'], float)
    nd = np.isfinite(E['tds'][int(np.argmin(E['a0']))]).sum(1)
    j = int(np.argmax(nd > 0))
    assert np.all(np.diff(z) > 0) and j > 0 and not nd[:j].any() and nd[j:].all()
    return float(z[j - 1]), float(z[j])


def main():
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    M = model.Modelo(model.TAGP, var, Dt)
    E = M.E
    tds, th = E['tds'], E['th']
    a0, w = E['a0'], np.asarray(E['w0'], float)
    w = w / w.sum()
    o = np.argsort(a0)
    a0s, ws = a0[o], w[o]
    A = np.asarray(Dt['A'], float).ravel()
    bordes = np.array([0.0, A[0] / 2.0, A[0], A[1], 1.0])
    jb = int(np.load(model.ruta(model.FINAL, 'plan') + '.npz')['P|' + model.TAGP][0][2])
    pz = np.asarray(M.Pz[jb], float)
    q = np.asarray(M.Um[0], float)
    res = {}
    for hor in (24, 48):
        acc = dict.fromkeys(('stopped', 'will_divide', 'stopped_daughter', 'cycling_daughter', 'high_or_M'), 0.0)
        Y = np.zeros((4,) + tds.shape[:2])
        faltas = []
        for kk in np.where(q > 1e-9)[0]:
            Tm = TWO_PI * M.rho[kk] * hor / 24.0
            n, nxt = ev._siguiente(tds, Tm)
            cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
            fin, g1 = np.isfinite(nxt), cls == 0
            for k, m in zip(acc, ((n == 0) & g1 & ~fin, (n == 0) & g1 & fin, (n >= 1) & g1 & ~fin, (n >= 1) & g1 & fin, cls >= 1)):
                acc[k] += q[kk] * np.einsum('ij,i,j->', m.astype(float), w, pz)
            Y += q[kk] * np.stack([(n == 0) & g1, (n >= 1) & g1, (cls == 1) | (cls == 2), cls == 3]).astype(float)
            faltas.append(((nxt - Tm) / (TWO_PI * M.rho[kk]) * 24.0)[(n >= 1) & g1 & fin])
        t1 = sum(acc.values())
        Yo = np.einsum('cij,j->ci', Y, pz)[:, o]
        G = []
        for g in range(4):
            sel = (a0s >= bordes[g]) & ((a0s < bordes[g + 1]) if g < 3 else (a0s <= 1.0 + 1e-12))
            mg = np.einsum('ci,i->c', Yo[:, sel], ws[sel])
            G.append(np.round(100 * mg / mg.sum(), 2).tolist())
        res[str(hor)] = dict(onset={k: round(100 * v / t1, 2) for k, v in acc.items()},
                             cycling=round(100 * sum(acc[k] for k in ('will_divide', 'cycling_daughter', 'high_or_M')) / t1, 2),
                             t_next=np.round(np.percentile(np.concatenate(faltas), [10, 50, 90]), 1).tolist(), by_group=G)
    z0, z1 = nodos_umbral(E)
    res['switch_nodes'] = [round(z0, 4), round(z1, 4)]
    res['above_switch'] = [round(100 * float(1.0 - ndtr((z - M.MU[jb]) / M.SG[jb])), 2) for z in (z1, z0)]
    with open(os.path.join(model.DOCS, 'palbociclib_fates.json'), 'w', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
