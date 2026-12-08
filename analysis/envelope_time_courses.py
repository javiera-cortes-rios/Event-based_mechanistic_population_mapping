import os
import sys
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import loadmat, savemat

import population_model as model
import ode_parameter_sets as sets
from fig3_data import T3

OUT = os.path.join(model.DOCS, 'envelope_time_courses')
SAL = os.path.join(model.DOCS, 'fig3_envelope')
HORAS = tuple(range(0, 49, 3))
COLS = {model.TAGP: [1, 2], model.TAGN: [1, 2, 3]}


def curvas_palbo(M, CB):
    F, R0 = [], None
    for R, ip in CB:
        nod = np.where(M.Um[R] > 1e-12)[0]
        if R != R0:
            Q, R0 = [model.reading.palbo_persistente(M.E, float(h), M.kappa, M.Od, M.rho[nod]) for h in HORAS], R
        m = np.stack([np.einsum('cjk,j,k->c', x, M.Pz[ip], M.Um[R, nod]) for x in Q])
        F.append(100 * (np.stack([m[:, :31].sum(1), m[:, 31], m[:, 32], m[:, 33]], 1) / m.sum(1)[:, None]))
    return F


def curso_noco(M, R, ip, ih):
    f = []
    for h in HORAS:
        _, ff = M.masas((float(h),), pares=np.array([ip]), filas=np.array([R]), hd=M.holds[ih])[float(h)]
        f.append(ff[:, 0, 0] / ff[:, 0, 0].sum())
    return 100 * np.array(f)


def combinaciones(tag):
    pt = np.load(model.ruta(model.FINAL, 'plan') + '.npz')['P|' + tag][0]
    mi = np.unique(np.load(model.ruta(model.FINAL, tag + '_miembros') + '.npz')['idx'][:, COLS[tag]], axis=0)
    return np.concatenate([pt[COLS[tag]][None], mi], 0).astype(np.int64)


def calcular(trozo):
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    c = sets.escalas()
    CB = {tag: combinaciones(tag) for tag in COLS}
    os.makedirs(OUT, exist_ok=True)
    k, n = trozo
    for p in sets.conjuntos()[k::n]:
        out = {}
        for tag in COLS:
            sets.usar_juego(model, p)
            M = model.Modelo(tag, var, Dt)
            M.rho = M.rho / c[p]
            if tag == model.TAGP:
                F = curvas_palbo(M, CB[tag])
            else:
                F = [curso_noco(M, int(f[0]), int(f[1]), int(f[2])) for f in CB[tag]]
            out[tag[:3] + '_fases'] = np.stack(F).astype(np.float32)
        np.savez_compressed(os.path.join(OUT, '%s_P%04d.npz' % (model.FINAL, p)), **out)


def juntar():
    conj = sets.conjuntos()
    mat = {k: v for k, v in loadmat(os.path.join(model.DOCS, 'fig3_data.mat'), squeeze_me=True).items() if not k.startswith('__')}
    horas = np.array(HORAS, float)
    mat['horas'] = horas
    res = dict(conjuntos_ode=len(conj), cubiertas={}, tabla_B={})
    Z = [np.load(os.path.join(OUT, '%s_P%04d.npz' % (model.FINAL, p))) for p in conj]
    for tag, d in ((model.TAGP, 'p'), (model.TAGN, 'n')):
        drug = tag[:3]
        T = T3[drug]
        F = np.stack([np.asarray(z[drug + '_fases'], float) @ T.T for z in Z])
        y = F[0, 0]
        mat.update({d + '_y': y, d + '_lo': np.minimum(F[0, 1:].min(0), y), d + '_hi': np.maximum(F[0, 1:].max(0), y), d + '_loE': F.min((0, 1)), d + '_hiE': F.max((0, 1))})
        if drug == 'ICn':
            res['noco_salieron_de_mitosis_pct'] = {'%d' % hor: float(np.asarray(Z[0]['ICn_fases'], float)[0, int(np.argmin(np.abs(horas - hor))), 3]) for hor in (24, 48)}
        X = [np.load(os.path.join(model.DOCS, 'envelope_distributions', '%s_%s_P%04d.npz' % (model.FINAL, drug, p))) for p in conj]
        for hor in (24, 48):
            H = np.stack([np.asarray(x['h%d' % hor], float) for x in X])
            lo, hi = H.min((0, 1)), H.max((0, 1))
            obs, sd = np.asarray(mat['%s_obs%d' % (d, hor)], float), np.asarray(mat['%s_sd%d' % (d, hor)], float)
            cb = (hi >= obs - 2 * sd) & (lo <= obs + 2 * sd)
            mat.update({'%s_lo%d' % (d, hor): lo, '%s_hi%d' % (d, hor): hi})
            res['cubiertas']['%s %d' % (drug, hor)] = int(cb.sum())
            Fx = np.stack([np.asarray(x['f%d' % hor], float) for x in X])
            Fx = 100 * (Fx / Fx.sum(-1, keepdims=True)) @ T.T
            res['tabla_B']['%s %d' % (drug, hor)] = dict(medido=np.round(mat['%s_dato%d' % (d, hor)], 3).tolist(), sd=np.round(mat['%s_sdc%d' % (d, hor)], 3).tolist(),
                                                         conjunta=[Fx.min((0, 1)).round(3).tolist(), Fx.max((0, 1)).round(3).tolist()])
    savemat(SAL + '.mat', mat)
    with open(SAL + '.json', 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    paso = sys.argv[1] if len(sys.argv) > 1 else ''
    tr = sys.argv[sys.argv.index('--chunk') + 1] if '--chunk' in sys.argv else '0/1'
    if paso == 'compute':
        calcular(tuple(int(x) for x in tr.split('/')))
    elif paso == 'combine':
        juntar()
