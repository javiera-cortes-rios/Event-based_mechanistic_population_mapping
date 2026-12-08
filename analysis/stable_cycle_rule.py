import os
import json
from multiprocessing import Pool
import numpy as np
from scipy.io import loadmat
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, 'results', 'ode_sets')
VENTANA, N = 24.505, 120
ar = loadmat(os.path.join(ROOT, 'data', 'PLE_PALBONOCO13102024.mat'), squeeze_me=True, struct_as_record=False, variable_names=['ar'])['ar']
lab = [str(x) for x in np.atleast_1d(ar.pLabel)]
qlog = np.asarray(ar.qLog10, float).ravel()
pmle = np.asarray(ar.p, float).ravel()
ps, c2s = np.atleast_1d(ar.ple.ps), np.atleast_1d(ar.ple.chi2s)


def valores(p):
    v = np.where(qlog > 0, 10.0 ** p, p)
    return {k: float(v[i]) for i, k in enumerate(lab)}


def g1s(q):
    return [0.424005946 - q['offset_p21'], 0.382223409 - q['offset_Cd'], q['init_E2F_G1'], 0.801668302 - q['offset_Ce'],
            0.650486914 - q['offset_Ca'], 0.239342806 - q['offset_Cb']]


def rhs(t, y, q):
    p21, Cd, E2F, Ce, Ca, Cb = y
    return [q['Vsp'] * E2F - q['Vsp'] * p21 * Cb / (Cb + q['kx']),
            q['Vsd'] * E2F - q['Vsd'] * (Cd / (q['kdd'] + Cd)),
            (1 - E2F) * (q['kpiii'] / (q['kpiii'] + Cb)) * (Cd / (q['kdd1'] + Cd) + Ce * (q['kpi'] / (q['kpi'] + p21)))
            - E2F * Ca * (q['kpii'] / (q['kpii'] + p21)),
            q['Vse'] * E2F - q['Vse'] * (Ce / (q['kde'] + Ce)) * Ca * (q['kpii'] / (q['kpii'] + p21)),
            q['Vsa'] * E2F - q['Vsa'] * (Ca / (q['kda'] + Ca)),
            q['Vsb'] * Ca * (q['kpii'] / (q['kpii'] + p21)) - q['Vsb'] * (Cb / (q['kdb'] + Cb))]


def fila_de(o):
    i = lab.index(o['perfil'])
    c2 = np.asarray(c2s[i], float).ravel()
    for r in (o['fila'] - 1, o['fila']):
        if 0 <= r < c2.size and abs((c2[r] - np.nanmin(c2)) - o['dchi2']) < 1e-6:
            return np.asarray(ps[i], float)[r]


def ventana(p):
    q = valores(p)
    T = 2 * np.pi * 100
    s = solve_ivp(rhs, (0, T), g1s(q), t_eval=np.arange(0, T, 0.002), args=(q,), method='LSODA', rtol=1e-9, atol=1e-11)
    e = s.y[2]
    pk, _ = find_peaks(e, prominence=0.05 * (e.max() - e.min()))
    tp = np.array([s.t[k] + 0.5 * (e[k - 1] - e[k + 1]) / (e[k - 1] - 2 * e[k] + e[k + 1]) * (s.t[1] - s.t[0]) for k in pk])
    return float(np.mean(np.diff(tp[tp <= VENTANA]) / (2 * np.pi)))


def periodo(p, metodo='LSODA'):
    q = valores(p)
    T = 2 * np.pi * 400
    t = np.linspace(0, T, 400 * 300 + 1)
    s = solve_ivp(rhs, (0, T), g1s(q), t_eval=t, args=(q,), method=metodo, rtol=1e-9, atol=1e-11)
    if not s.success:
        return None
    cb = s.y[5]
    pk, _ = find_peaks(cb, prominence=0.05 * (cb.max() - cb.min()))
    tp = np.array([t[k] + 0.5 * (cb[k - 1] - cb[k + 1]) / (cb[k - 1] - 2 * cb[k] + cb[k + 1]) * (t[1] - t[0]) for k in pk])
    return float(np.diff(tp[-6:]).mean())


def main():
    with open(os.path.join(D, 'ode_set_draw.json'), encoding='utf-8') as f:
        orden = json.load(f)['orden'][:N]
    P = [fila_de(o) for o in orden]
    with Pool() as pool:
        V = pool.map(ventana, P)
        S = pool.map(periodo, [pmle] + P)
    ref = S.pop(0)
    S = [s if s is not None else periodo(p, 'Radau') for s, p in zip(S, P)]
    conservados = [o['pos'] for o, s, v in zip(orden, S, V) if abs(s / (2 * np.pi) / v - 1) <= 0.05]
    arranques = [dict(pos=o['pos'], y0=g1s(valores(p))) for o, s, p in zip(orden, S, P) if o['pos'] in conservados and abs(s / ref - o['c']) > 0.01]
    with open(os.path.join(D, 'stable_cycle_rule.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(conservados=conservados, arranques=arranques), f, indent=1)


if __name__ == '__main__':
    main()
