import os
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import stored_events as a

ROOT = os.path.dirname(HERE)
DOCS = os.path.join(ROOT, 'results')
TWO_PI = 2.0 * np.pi
_OMITIDA = {}


def fronteras():
    with open(os.path.join(DOCS, 'sub2n', 'sub2n_composition.json'), encoding='utf-8') as f:
        comp = np.array(json.load(f)['datos']['sin tratar 24 h']['media'], float)
    c = np.cumsum(comp)[:3] / comp.sum()
    return -np.log2(1.0 - 0.5 * c), comp / comp.sum()


def divisiones(D, L=0.5):
    return D['fin'] & (D['carry'] | (D['hpk'] >= L * D['cbRefPeak']))


def division_omitida(drug, L=0.5):
    if (drug, L) in _OMITIDA:
        return _OMITIDA[(drug, L)]
    D = a.datos(drug)
    a0 = np.asarray(D['t0'], float).ravel() / TWO_PI
    td1 = np.where(divisiones(D, L), D['td'], np.inf).min(axis=2)
    pronto = np.where(td1 < 0.5 * TWO_PI, td1, np.inf)
    extra = np.full(td1.shape, np.inf)
    orden = np.argsort(a0)
    tramo = [m for m in orden if 0.70 <= a0[m] <= 0.90]
    for j in range(td1.shape[1]):
        ok = [m for m in tramo if np.isfinite(pronto[m, j])]
        for m in tramo:
            if np.isfinite(pronto[m, j]):
                continue
            lo = [q for q in ok if a0[q] < a0[m]]
            hi = [q for q in ok if a0[q] > a0[m]]
            if lo and hi and (a0[hi[0]] - a0[lo[-1]]) < 0.08:
                q0, q1 = lo[-1], hi[0]
                extra[m, j] = pronto[q0, j] + (a0[m] - a0[q0]) / (a0[q1] - a0[q0]) * (pronto[q1, j] - pronto[q0, j])
    _OMITIDA[(drug, L)] = extra
    return extra


def cargar(drug, A, L=0.5):
    D = a.datos(drug)
    extra = division_omitida(drug, L)
    tds = np.sort(np.concatenate([np.where(divisiones(D, L), D['td'], np.inf), extra[:, :, None]], axis=2), axis=2)
    nmax = int(np.isfinite(tds).sum(axis=2).max())
    tds = np.concatenate([tds[:, :, :nmax], np.full(tds.shape[:2] + (1,), np.inf)], axis=2)
    t0 = np.asarray(D['t0'], float).ravel().copy()
    a0 = t0 / TWO_PI
    w0 = 2.0 ** (-a0)
    w0 = w0 / w0.sum()
    return dict(z=np.asarray(D['z'], float).ravel().copy(), t0=t0, a0=a0, w0=w0, tds=tds, th=np.array([1.0 - A[2], 1.0 - A[1], 1.0 - A[0]]))


def _siguiente(tds, Tm):
    n = (tds[:, :, :-1] <= Tm).sum(axis=2)
    nxt = np.take_along_axis(tds, n[:, :, None], 2)[:, :, 0]
    return n, nxt


def normal_en_z(z, mu, sig):
    Zm = np.exp(-0.5 * ((z[None, :] - np.atleast_1d(mu)[:, None]) / np.atleast_1d(sig)[:, None]) ** 2)
    return Zm / Zm.sum(axis=1, keepdims=True)
