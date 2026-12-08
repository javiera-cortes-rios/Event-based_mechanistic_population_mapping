import os
import json
import numpy as np

import nocodazole_routes as routes

CLAVE = {'untreated': 'sin tratar', 'palbociclib': 'palbociclib', 'nocodazole': 'nocodazol'}
POZOS_PALBO = (10, 11, 12)
KI_BAJO = 3.5
_CACHE = {}


def dos_montones(x, n_it=300):
    x = np.asarray(x, float)
    lo, hi = np.percentile(x, [0.5, 99.5])
    x = x[(x >= lo) & (x <= hi)]
    s0 = x.std()
    q1, q3 = np.percentile(x, [25, 75])
    mu, sg, w = np.array([q1, q3]), np.array([0.6 * s0, 0.6 * s0]), np.array([0.5, 0.5])
    for _ in range(n_it):
        p = w[None, :] * np.exp(-0.5 * ((x[:, None] - mu[None, :]) / sg[None, :]) ** 2) / sg[None, :]
        r = p / np.maximum(p.sum(1, keepdims=True), 1e-300)
        nk = r.sum(0)
        w, mu = nk / x.size, (r * x[:, None]).sum(0) / nk
        sg = np.sqrt(np.maximum((r * (x[:, None] - mu[None, :]) ** 2).sum(0) / nk, (0.02 * s0) ** 2))
    o = np.argsort(mu)
    return w[o], mu[o], sg[o]


def base():
    if not _CACHE:
        XD, TP, WELL, I = routes.cargar_dato()
        with open(os.path.join(routes.DOCS, 'marker_states.json'), encoding='utf-8') as f:
            U = json.load(f)['umbrales']
        piso = {}
        for placa in (24, 48):
            X = XD[(TP == placa) & np.isin(WELL, POZOS_PALBO)]
            nc = (X[:, I['pHH3']] <= U['pHH3'][str(placa)]) & (X[:, I['pRB']] <= U['pRB']['umbral'])
            _, mu_, sg_ = dos_montones(X[nc, I['Ki67-2']])
            piso[placa] = (float(mu_[0]), float(sg_[0]))
        _CACHE.update(XD=XD, TP=TP, WELL=WELL, I=I, U=U, piso=piso)
    return _CACHE
