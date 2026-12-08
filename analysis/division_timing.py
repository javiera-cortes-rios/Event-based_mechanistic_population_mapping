import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

import population_model as model
from population_model import TWO_PI
from palbociclib_fates import nodos_umbral


def main():
    var = model.VARIANTES[model.FINAL]
    M = model.Modelo(model.TAGP, var, model.datos(var))
    E = M.E
    tds, z = E['tds'], np.asarray(E['z'], float)
    a0, w = np.asarray(E['a0'], float), np.asarray(E['w0'], float)
    w = w / w.sum()
    pz = np.asarray(M.Pz[int(np.load(model.ruta(model.FINAL, 'plan') + '.npz')['P|' + model.TAGP][0][2])], float)
    q = np.asarray(M.Um[0], float)
    arriba = z >= nodos_umbral(E)[1]
    nd = np.isfinite(tds[int(np.argmin(a0))]).sum(1)
    ndiv = np.isfinite(tds).sum(2)
    W = w[:, None] * pz[None, :]
    dos = ndiv >= 2
    t2, p2, primera = [], [], 0.0
    for kk in np.where(q > 1e-9)[0]:
        hpu = 24.0 / (TWO_PI * float(M.rho[kk]))
        t2.append((tds[:, :, 1] * hpu)[dos])
        p2.append((q[kk] * W)[dos])
        d1 = tds[:, :, 0] * hpu
        primera += float((q[kk] * W)[np.isfinite(d1) & (d1 > 24.0)].sum())
    t2, p2 = np.concatenate(t2), np.concatenate(p2)
    o = np.argsort(t2)
    c = (np.cumsum(p2[o]) - 0.5 * p2[o]) / p2.sum()
    res = dict(z_1div=[round(float(z[nd == 1].min()), 4), round(float(z[nd == 1].max()), 4)],
               lineages_pct={str(n): float(100 * W[:, arriba][ndiv[:, arriba] == n].sum() / W[:, arriba].sum()) for n in (1, 2)},
               second_div_pct=float(100 * W[dos].sum()), second_div_h=[float(np.interp(x, c, t2[o])) for x in (0.1, 0.5, 0.9)],
               first_div_after_24h_pct=float(100 * primera / W[ndiv >= 1].sum()))
    with open(os.path.join(model.DOCS, 'division_timing.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
