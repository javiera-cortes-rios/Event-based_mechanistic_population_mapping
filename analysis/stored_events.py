import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_v] = '1'

import h5py
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INTER = os.path.join(ROOT, 'outputs', 'intermediate')
_CACHE = {}


def ruta_principal(drug):
    return os.path.join(INTER, 'DivisionEvents_%s.mat' % drug)


RUTA = ruta_principal


def phi_pearson(C):
    C = np.asarray(C, float)
    N = C.sum(axis=1, keepdims=True)
    p = C.sum(axis=0) / C.sum()
    E = N * p[None, :]
    m = E > 0
    X2 = float((((C - E) ** 2)[m] / E[m]).sum())
    df = (C.shape[0] - 1) * (int(m.any(axis=0).sum()) - 1)
    return X2 / max(df, 1)


def cargar(path):
    with h5py.File(path, 'r') as h:
        E = h['Events']
        t3 = lambda k: np.transpose(np.array(E[k]), (2, 1, 0))
        td, tp, hp = t3('tDivision'), t3('tPeak'), t3('hPeak')
        carry = t3('divisionIsCarryIn') > 0.5
        t0, z = np.array(E['t0']).ravel(), np.array(E['zGrid']).ravel()
        ref = float(np.array(E['reference']['cbRefPeak']).ravel()[0])
    Ev = td.shape[2]
    tp = np.where(np.isfinite(tp), tp, np.inf)
    orden = np.argsort(tp, axis=2)
    tps = np.take_along_axis(tp, orden, axis=2)
    idx = np.empty(td.shape, np.int64)
    for e in range(Ev):
        idx[:, :, e] = (tps < td[:, :, e][:, :, None]).sum(axis=2) - 1
    ok = (idx >= 0) & np.isfinite(td)
    hpk = np.where(ok, np.take_along_axis(np.take_along_axis(hp, orden, axis=2), np.clip(idx, 0, Ev - 1), axis=2), np.inf)
    return dict(t0=t0, z=z, td=td, fin=np.isfinite(td), carry=carry, hpk=hpk, cbRefPeak=ref)


def datos(drug):
    if drug not in _CACHE:
        _CACHE.clear()
        _CACHE[drug] = cargar(RUTA(drug))
    return _CACHE[drug]
