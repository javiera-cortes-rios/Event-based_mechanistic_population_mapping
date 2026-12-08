import os
import json
import numpy as np
from scipy.ndimage import gaussian_filter1d

import nocodazole_routes as routes

POZOS = {'sin tratar': (1, 2, 3), 'nocodazol': (7, 8, 9), 'palbociclib': (10, 11, 12)}
CONDS = [('sin tratar', 24), ('palbociclib', 24), ('palbociclib', 48), ('nocodazol', 24), ('nocodazol', 48)]
T_MITOSIS, T_CICLO = 48.0 / 60.0, 21.0


def densidad(x, n=400, suav=6, lo_q=0.5, hi_q=99.5):
    lo, hi = np.percentile(x, [lo_q, hi_q])
    h, e = np.histogram(x, bins=n, range=(lo, hi), density=True)
    return 0.5 * (e[1:] + e[:-1]), gaussian_filter1d(h, suav), hi - lo


def valle(x, sep_min=0.15, min_rel=0.02):
    c, k, rango = densidad(x)
    pk = np.where((k[1:-1] > k[:-2]) & (k[1:-1] >= k[2:]))[0] + 1
    pk = pk[k[pk] > min_rel * k.max()]
    i1 = pk[int(np.argmax(k[pk]))]
    otros = [p for p in pk if abs(c[p] - c[i1]) > sep_min * rango]
    i2 = max(otros, key=lambda p: k[p])
    a, b = sorted((i1, i2))
    iv = a + int(np.argmin(k[a:b + 1]))
    return float(c[iv]), float(c[a]), float(c[b])


def umbral_mitotico(h):
    h = np.sort(h[np.isfinite(h)])
    uq = np.unique(h)
    encima = 1.0 - np.searchsorted(h, uq, side='right') / h.size
    return float(uq[int(np.argmax(encima <= 2.0 ** (T_MITOSIS / T_CICLO) - 1.0))])


def main():
    XD, TP, WELL, I = routes.cargar_dato()

    def sel(placa, cond, marcador):
        return XD[(TP == placa) & np.isin(WELL, POZOS[cond]), I[marcador]]

    t24 = umbral_mitotico(sel(24, 'sin tratar', 'pHH3'))
    U = dict(pRB=dict(umbral=valle(sel(24, 'sin tratar', 'pRB'))[0]),
             pHH3={'24': t24, '48': t24 + float(np.median(sel(48, 'palbociclib', 'pHH3')) - np.median(sel(24, 'palbociclib', 'pHH3')))}, DNA={})
    for cond, placa in CONDS:
        x = sel(placa, cond, 'DNA')
        v, d2, d4 = valle(x)
        U['DNA']['%s %d h' % (cond, placa)] = dict(valle=v, d2=d2, d4=d4)
    with open(os.path.join(routes.DOCS, 'marker_states.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(umbrales=U), f, indent=1)


if __name__ == '__main__':
    main()
