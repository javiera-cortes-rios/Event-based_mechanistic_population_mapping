import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import savemat

import population_model as model
import measured_axis as K

SAL = os.path.join(model.DOCS, 'fig3_data')
T3 = {'ICp': np.array([[1, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]], float), 'ICn': np.array([[1, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0]], float)}


def hell(p, q):
    return float(np.sqrt(max(0.0, 1.0 - np.sqrt(np.asarray(p, float) * np.asarray(q, float)).sum())))


def clases_medidas():
    C = K.cargar()
    out = {}
    for drug, cond, placa in [('ICp', 'palbociclib', 24), ('ICn', 'nocodazole', 24), ('ICp', 'palbociclib', 48), ('ICn', 'nocodazole', 48),
                              ('sin', 'untreated', 24)]:
        c = C[(cond, placa)]
        e = K.estados(c['X'], cond, placa)
        pozo = np.asarray(c['pozo']).astype(int)
        g = [e['parada'], e['ciclo'], e['M'], e['parada'] & e['c4']]
        F = np.array([[(gi & (pozo == w)).sum() for gi in g] for w in np.unique(pozo)], float)
        out[(drug, placa)] = 100 * F / F[:, :3].sum(1, keepdims=True)
        out[(drug, placa, 'sub2n')] = float(100 * e['sub'].mean())
    return out


def main():
    Dt = model.datos(model.VARIANTES[model.FINAL])
    med = clases_medidas()
    res = dict(distribuciones={}, clases={}, sub2n_pct={})
    mat = {}
    for tag, d in ((model.TAGP, 'p'), (model.TAGN, 'n')):
        drug = tag[:3]
        Mb = np.load(model.ruta(model.FINAL, tag + '_miembros') + '.npz')
        for hor in (24, 48):
            C = np.asarray(model.dato(Dt, drug, hor), float)
            P = C / C.sum(1, keepdims=True)
            obs, sd, n = P.mean(0), P.std(0, ddof=1), C.sum(0)
            best = np.asarray(Mb['pt_h%d' % hor], float)[0]
            Hm = np.asarray(Mb['h%d' % hor], float)
            H = hell(best, n / n.sum())
            res['distribuciones']['%s %d' % (drug, hor)] = dict(H=H, bin19=[float(100 * obs[18]), float(100 * sd[18]), float(100 * best[18])],
                                                               bins_17_20=[float(100 * obs[16:20].sum()), float(100 * best[16:20].sum())])
            w3 = med[(drug, hor)][:, :3]
            fm, fs = w3.mean(0), w3.std(0, ddof=1)
            res['clases']['%s %d' % (drug, hor)] = dict(medido=fm.round(3).tolist(), sd=fs.round(3).tolist(),
                                                       replicado_prb_bajo=[float(med[(drug, hor)][:, 3].mean()), float(med[(drug, hor)][:, 3].std(ddof=1))])
            res['sub2n_pct']['%s %d' % (drug, hor)] = med[(drug, hor, 'sub2n')]
            mat.update({'%s_obs%d' % (d, hor): obs, '%s_sd%d' % (d, hor): sd, '%s_b%d' % (d, hor): best, '%s_lop%d' % (d, hor): Hm.min(0),
                        '%s_hip%d' % (d, hor): Hm.max(0), '%s_H%d' % (d, hor): H, '%s_dato%d' % (d, hor): fm, '%s_sdc%d' % (d, hor): fs})
    res['sub2n_pct']['untreated 24'] = med[('sin', 24, 'sub2n')]
    u = med[('sin', 24)]
    res['clases']['untreated 24'] = dict(medido=u[:, :3].mean(0).round(3).tolist(), replicado_prb_bajo=[float(u[:, 3].mean()), float(u[:, 3].std(ddof=1))])
    savemat(SAL + '.mat', mat)
    with open(SAL + '.json', 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
