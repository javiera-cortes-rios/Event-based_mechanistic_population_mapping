import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import savemat
from scipy.stats import gamma

import population_model as model
import measured_axis as K
import measured_data as measured
from population_model import ev, TWO_PI

NROW = 100
DT = 0.05
NT = int(round(48.0 / DT))
TM = (np.arange(NT) + 0.5) * DT
GRUPOS = ['early G1', 'late G1', 'G1/S', 'S/G2 or M']
NHOLD = 41


def reparto(shares, n=NROW):
    x = np.asarray(shares, float) / float(np.sum(shares)) * n
    k = np.floor(x).astype(int)
    k[np.argsort(-(x - k))[:n - k.sum()]] += 1
    return k


def elegir(w, n):
    c = np.cumsum(w) / w.sum()
    return np.minimum(np.searchsorted(c, (np.arange(n) + 0.5) / n), w.size - 1)


def tramos(st):
    cut = np.flatnonzero(np.diff(st)) + 1
    ini, fin = np.r_[0, cut], np.r_[cut, st.size]
    return [(float(a * DT), float(b * DT), int(st[a])) for a, b in zip(ini, fin)]


def cuantiles(x, w, qs=(0.1, 0.5, 0.9)):
    x, w = np.asarray(x, float).ravel(), np.asarray(w, float).ravel()
    ok = (w > 0) & np.isfinite(x)
    x, w = x[ok], w[ok]
    o = np.argsort(x)
    c = (np.cumsum(w[o]) - 0.5 * w[o]) / w[o].sum()
    return [round(float(np.interp(q, c, x[o])), 2) for q in qs]


def estado_palbo(d, thh, a0c, rho, a1k, t=TM):
    n = np.searchsorted(d, t, side='right')
    nxt = np.where(n < d.size, d[np.minimum(n, max(d.size - 1, 0))] if d.size else np.inf, np.inf)
    falta = nxt - t
    ult = d[np.maximum(n - 1, 0)] if d.size else np.full(t.size, np.nan)
    edad = np.where(n >= 1, (t - ult) * rho / 24.0, a0c + t * rho / 24.0)
    return np.where(falta <= thh[0], 2, np.where(falta <= thh[2], 1, np.where(np.isfinite(falta) | (edad < a1k), 0, 3)))


def estado_noco(e, h, rho, A, a0c, a1k, t=TM):
    if not np.isfinite(e):
        return np.where(a0c + t * rho / 24.0 < a1k, 0, 5)
    lejos = (e - t) > (A[2] - A[0]) * 24.0 / rho
    normal = (1.0 - A[2]) if e > 1e-9 else min(1.0 - A[2], max(1.0 - a0c, 0.0))
    fin_m = min(e + normal * 24.0 / rho, e + h)
    return np.where(t < e, np.where(lejos, 0, 1), np.where(t < fin_m, 2, np.where(t < e + h, 6, 7)))


def elegir_filas(T, filas, nh):
    sel = []
    for g in range(4):
        wh = np.array([T['w0'][(T['gf'] == g) & (T['g'] == hi)].sum() for hi in range(nh)])
        for hi, n_h in enumerate(reparto(wh, filas[g])):
            if n_h:
                m = np.flatnonzero((T['gf'] == g) & (T['g'] == hi))
                o = m[np.lexsort((T['orden'][m], T['edad'][m]))]
                sel += [(g, int(o[pos])) for pos in elegir(T['w0'][o], n_h)]
    return sel


def main():
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    A = np.asarray(Dt['A'], float)
    plan = np.load(model.ruta(model.FINAL, 'plan') + '.npz')
    M = model.Modelo(model.TAGP, var, Dt)
    E = M.E
    tds, th = E['tds'], np.asarray(E['th'], float)
    w = np.asarray(E['w0'], float)
    w = w / w.sum()
    a0 = np.asarray(E['a0'], float)
    pz = np.asarray(M.Pz[int(plan['P|' + model.TAGP][0][2])], float)
    q = np.asarray(M.Um[0], float)
    A1K = float(A[0] / M.kappa)
    bordes = np.array([A[0] / 2.0, A[0], A[1]])
    C = dict(g=[], w0=[], gf=[], edad=[], i=[], orden=[], k=[])
    for kk in np.where(q > 1e-9)[0]:
        rho = float(M.rho[kk])
        Tm = TWO_PI * rho
        n, nxt = ev._siguiente(tds, Tm)
        cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
        p0 = q[kk] * w[:, None] * pz[None, :]
        g = np.select([cls >= 1, n == 0, ~np.isfinite(nxt)], [3, 0, 1], 2)
        ii, jj = np.meshgrid(np.arange(w.size), np.arange(pz.size), indexing='ij')
        m = p0 * 2.0 ** n > 1e-14
        C['g'].append(g[m]); C['w0'].append(p0[m]); C['edad'].append(24.0 * a0[ii[m]] / rho)
        C['gf'].append(np.searchsorted(bordes, a0[ii[m]], side='right'))
        C['i'].append(ii[m]); C['orden'].append(jj[m]); C['k'].append(np.full(m.sum(), kk))
    C = {k: np.concatenate(v) for k, v in C.items()}
    sh_p = np.array([C['w0'][C['gf'] == g].sum() for g in range(4)]) / C['w0'].sum() * 100
    filas_p = reparto(sh_p)
    rows_p, grp_p, div_p = [], [], []
    for g, r in elegir_filas(C, filas_p, 4):
        i, j, kk = int(C['i'][r]), int(C['orden'][r]), int(C['k'][r])
        rho = float(M.rho[kk])
        hpu = 24.0 / (TWO_PI * rho)
        d = tds[i, j, :][np.isfinite(tds[i, j, :])] * hpu
        rows_p.append(tramos(estado_palbo(d, th * 24.0 / rho, a0[i], rho, A1K)))
        grp_p.append(g)
        div_p.append([float(x) for x in d if x <= 48.0])
    Mn = model.Modelo(model.TAGN, var, Dt)
    hold_k, hold_media = Mn.holds[int(plan['P|' + model.TAGN][0][3])]
    F = Mn.F
    jz = int(np.argmax(Mn.E['z']))
    tMn = np.asarray(F['tM'], float)[:, jz]
    wn0 = np.asarray(F['w'], float)[:, jz]
    a0n = np.asarray(F['a0'], float)
    cop = np.asarray(F['copio'], bool)[:, jz]
    qn = np.asarray(Mn.Um[0], float)
    hq = gamma(hold_k, scale=hold_media / hold_k).ppf((np.arange(NHOLD) + 0.5) / NHOLD)
    N = dict(g=[], w0=[], edad=[], e=[], orden=[], k=[], a0=[])
    for kk in np.where(qn > 1e-9)[0]:
        rho = float(Mn.rho[kk])
        e = tMn * 24.0 / (TWO_PI * rho)
        for h in hq:
            g = np.where(~np.isfinite(e), np.where(cop, 3, 0), np.where(e > 24.0, 3, np.where(e + h > 24.0, 1, 2)))
            N['g'].append(g); N['w0'].append(wn0 * qn[kk] / NHOLD); N['edad'].append(24.0 * a0n / rho); N['e'].append(e); N['a0'].append(a0n.copy())
            N['orden'].append(np.full(e.size, h)); N['k'].append(np.full(e.size, kk))
    N = {k: np.concatenate(v) for k, v in N.items()}
    N['gf'] = np.searchsorted(bordes, N['a0'], side='right')
    sh_n = np.array([N['w0'][N['gf'] == g].sum() for g in range(4)]) / N['w0'].sum() * 100
    filas_n = reparto(sh_n)
    rows_n, grp_n = [], []
    for g, r in elegir_filas(N, filas_n, 3):
        rows_n.append(tramos(estado_noco(float(N['e'][r]), float(N['orden'][r]), float(Mn.rho[int(N['k'][r])]), A, float(N['a0'][r]), A1K)))
        grp_n.append(g)
    llega = np.isfinite(N['e'])
    salida = N['e'] + N['orden']
    m = (N['g'] >= 1) & llega
    reloj = {}
    for hor in (24.0, 48.0):
        x2, w2 = [], []
        for kk in np.where(q > 1e-9)[0]:
            rho = float(M.rho[kk])
            Tm = TWO_PI * rho * hor / 24.0
            hpu = 24.0 / (TWO_PI * rho)
            n, nxt = ev._siguiente(tds, Tm)
            cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
            ult = np.take_along_axis(tds, np.maximum(n - 1, 0)[:, :, None], 2)[:, :, 0]
            tl = np.where(n >= 1, (Tm - ult) * hpu, (a0[:, None] * TWO_PI + Tm) * hpu)
            m2 = cls == 0
            x2.append(tl[m2])
            w2.append((q[kk] * w[:, None] * pz[None, :] * 2.0 ** n)[m2])
        reloj['palbociclib %d h, low pRB' % hor] = cuantiles(np.concatenate(x2), np.concatenate(w2))
        ya = llega & (salida <= hor)
        reloj['nocodazole %d h, left mitosis' % hor] = cuantiles((hor - salida)[ya], N['w0'][ya])
        g1 = N['g'] == 0
        reloj['nocodazole %d h, stopped in G1' % hor] = cuantiles((N['edad'] + hor)[g1], N['w0'][g1])
    Cd = K.cargar()

    def ki67(cond, placa, clase):
        c = Cd[(cond, placa)]
        e_ = K.estados(np.asarray(c['X']), cond, placa)
        s = {'low pRB': e_['parada'], '2N DNA, low pRB': e_['parada'] & ~e_['c4'], 'replicated DNA, low pRB': e_['parada'] & e_['c4']}[clase]
        pozo = np.asarray(c['pozo'])
        per = [float(100 * e_['on'][s & (pozo == wl)].mean()) for wl in np.unique(pozo)]
        return dict(mean=round(float(np.mean(per)), 2), sd=round(float(np.std(per, ddof=1)), 2))

    filas_k = [('nocodazole', 24, 'left mitosis', 'replicated DNA, low pRB'), ('nocodazole', 48, 'left mitosis', 'replicated DNA, low pRB'),
               ('nocodazole', 24, 'stopped in G1', '2N DNA, low pRB'), ('nocodazole', 48, 'stopped in G1', '2N DNA, low pRB'),
               ('palbociclib', 24, 'low pRB', 'low pRB'), ('palbociclib', 48, 'low pRB', 'low pRB')]
    filas_k.sort(key=lambda f: (f[1], reloj['%s %d h, %s' % f[:3]][1]))
    piso = measured.base()['piso']
    res = dict(ki67=dict(rows=[dict(drug=f[0], hour=f[1], model_class=f[2], t_model=reloj['%s %d h, %s' % f[:3]], **ki67(f[0], f[1], f[3])) for f in filas_k],
                         untreated=ki67('untreated', 24, 'low pRB')['mean'],
                         threshold={str(pl): float(piso[pl][0] + measured.KI_BAJO * piso[pl][1]) for pl in (24, 48)}),
               palbociclib=dict(shares=np.round(sh_p, 2).tolist(), rows=filas_p.tolist(), t_stop=round(A1K * 24.0 / float(M.vel[0]), 2)),
               nocodazole=dict(entry=cuantiles(N['e'][m], N['w0'][m]), exit=cuantiles(salida[m], N['w0'][m])))
    mat = {}
    for tag, rows, grp, sh in (('p', rows_p, grp_p, sh_p), ('n', rows_n, grp_n, sh_n)):
        S = np.full((len(rows), max(len(r) for r in rows), 3), np.nan)
        for a, r in enumerate(rows):
            S[a, :len(r), :] = np.array(r)
        mat['seg_' + tag] = S
        mat['grp_' + tag] = np.array(grp, float) + 1
        mat['names_' + tag] = np.array(GRUPOS, dtype=object)
        mat['share_' + tag] = np.array(sh, float)
    Dv = np.full((len(div_p), max(max(len(x) for x in div_p), 1)), np.nan)
    for a, x in enumerate(div_p):
        Dv[a, :len(x)] = x
    mat['div_p'] = Dv
    savemat(os.path.join(model.DOCS, 'fig4_timelapse_data.mat'), mat)
    with open(os.path.join(model.DOCS, 'fig4_timelapse_data.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
