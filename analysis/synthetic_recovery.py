import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

import population_model as model

ev, stored, B, PISO, TWO_PI = model.ev, model.stored, model.B, model.PISO, model.TWO_PI
OUT = os.path.join(model.DOCS, 'synthetic_recovery')
SEMILLA, N_REP = 20261201, 20
with open(os.path.join(model.DOCS, 'joint_fit', 'model.json'), encoding='utf-8') as _f:
    _IV = json.load(_f)['intervalos']  # the six estimates of the final model (fit_joint_model)
SITIO_V = (_IV['sitio_c_pi']['mejor'], _IV['sitio_sd_pi']['mejor'])
PAL_V = (_IV['palbo_mu']['mejor'], _IV['palbo_sd']['mejor'])
HOLD_V = (float(_IV['hold_forma']['mejor']), _IV['hold_media_h']['mejor'])
VERDADES = [
    ('fitted', PAL_V, HOLD_V),
    ('palbociclib more sensitive', (-0.2, PAL_V[1]), HOLD_V),
    ('palbociclib less sensitive', (0.45, PAL_V[1]), HOLD_V),
    ('palbociclib narrower', (PAL_V[0], 0.10), HOLD_V),
    ('palbociclib wider', (PAL_V[0], 0.60), HOLD_V),
    ('retention shorter', PAL_V, (64.0, round(HOLD_V[1] - 1.5, 3))),
    ('retention longer', PAL_V, (64.0, round(HOLD_V[1] + 1.5, 3))),
    ('retention narrower', PAL_V, (256.0, HOLD_V[1])),
    ('retention wider', PAL_V, (16.0, HOLD_V[1])),
]


class Base:
    def __init__(self):
        var = model.VARIANTES[model.FINAL]
        self.Dt = Dt = model.datos(var)
        self.oc = Dt['Od']
        self.Mp = Mp = model.Modelo(model.TAGP, var, Dt)
        Mn = model.Modelo(model.TAGN, var, Dt)
        self.malla, self.gk, self.KsU = np.array(Dt['malla']), np.asarray(Dt['inv']), Dt['KsU']
        self.sup = [np.where(k > 0)[0] for k in self.KsU]
        self.Kxp, self.Kxn = self.oc['K_M'], self.oc['K_held']
        self.mp = Mp.masas((24,))[24][0][:, :, 0]
        self.hk, self.hm = np.array(Mn.holds, float).T
        self.mn = np.stack([Mn.masas((24,), hd=hd)[24][0][:, 0, 0] for hd in Mn.holds], 1)
        self.MU, self.SG, self.Pz = np.asarray(Mp.MU, float), np.asarray(Mp.SG, float), np.asarray(Mp.Pz, float)
        w0 = np.asarray(Mp.E['w0'], float)
        self.w, self.z = w0 / w0.sum(), np.asarray(Mp.E['z'], float)
        self.Fw = np.einsum('cij,i->cj', self.destinos_ms(24.0), self.w)
        g = np.where((np.abs(self.malla[:, 0] - SITIO_V[0]) < 1e-9) & (np.abs(self.malla[:, 1] - SITIO_V[1]) < 1e-9))[0][0]
        self.s_v = int(self.gk[g])

    def destinos_ms(self, hor):
        M, E = self.Mp, self.Mp.E
        tds, th, q = E['tds'], E['th'], M.Um[0]
        F = np.zeros((3,) + tds.shape[:2])
        for kk in np.where(q > 1e-9)[0]:
            Tm = TWO_PI * M.rho[kk] * hor / 24.0
            n, nxt = ev._siguiente(tds, Tm)
            cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
            fin = np.isfinite(nxt)
            F[0] += q[kk] * ((n == 0) & (cls == 0) & ~fin)
            F[1] += q[kk] * ((n >= 1) & (cls == 0) & ~fin)
            F[2] += q[kk] * (((cls == 0) & fin) | (cls >= 1))
        return F

    def par(self, mu, sd):
        return int(np.where((np.abs(self.MU - mu) < 1e-9) & (np.abs(self.SG - sd) < 1e-9))[0][0])

    def hold(self, k, m):
        return int(np.where((np.abs(self.hk - k) < 1e-9) & (np.abs(self.hm - m) < 1e-9))[0][0])

    def tabla_D(self, m, n, Kx):
        oc = self.oc
        tot = m.sum(0)
        base = m[:B] + m[31][None] * oc['K_C'][:, None] + m[32][None] * oc['K_G2'][:, None] + m[33][None] * Kx[:, None]
        base = np.maximum(base, PISO * tot[None])
        L0 = np.log(base)
        c0 = float((n[n > 0] * np.log(n[n > 0] / n.sum())).sum())
        a0 = n @ L0 - n.sum() * np.log(tot)
        D = np.empty((len(self.KsU), m.shape[1]))
        for s, bs in enumerate(self.sup):
            d = np.log(base[bs] + m[30][None] * self.KsU[s, bs][:, None]) - L0[bs]
            D[s] = 2.0 * (c0 - (a0 + n[bs] @ d))
        return D

    def h(self, m, s, Kx):
        return model.histo(m[:, None], self.KsU[s][None], Kx, self.Dt)[:, 0]

    def destinos(self, pz):
        f = self.Fw @ pz
        return (100 * f / f.sum()).tolist()


def intervalo(x, y, Jmin):
    xs = np.unique(x)
    ok = np.array([y[x == v].min() for v in xs]) <= Jmin + 3.84
    return float(xs[ok].min()), float(xs[ok].max())


def ajustar(Bs, Cp, Cn):
    phi_p, phi_n = float(stored.phi_pearson(Cp)), float(stored.phi_pearson(Cn))
    Gpf = Bs.tabla_D(Bs.mp, Cp.sum(0), Bs.Kxp) / phi_p
    Dn = Bs.tabla_D(Bs.mn, Cn.sum(0), Bs.Kxn) / phi_n
    Gp, Gn = Gpf.min(1), Dn.min(1)
    s = int((Gp + Gn).argmin())
    return dict(J=float(Gp[s] + Gn[s]), p=int(Gpf[s].argmin()), hd=int(Dn[s].argmin()), Gpf=Gpf, Dn=Dn, Gp=Gp, Gn=Gn, phi_p=phi_p, phi_n=phi_n)


def intervalos(Bs, a):
    Jmin = a['J']
    Jpar, Jhold, Jg = (a['Gpf'] + a['Gn'][:, None]).min(0), (a['Gp'][:, None] + a['Dn']).min(0), (a['Gp'] + a['Gn'])[Bs.gk]
    return dict(sitio_c=intervalo(Bs.malla[:, 0], Jg, Jmin), sitio_sd=intervalo(Bs.malla[:, 1], Jg, Jmin), palbo_mu=intervalo(Bs.MU, Jpar, Jmin),
                palbo_sd=intervalo(Bs.SG, Jpar, Jmin), hold_media=intervalo(Bs.hm, Jhold, Jmin), hold_forma=intervalo(Bs.hk, Jhold, Jmin))


def pozos(rng, h, N, phi):
    a0 = (float(np.mean(N)) - phi) / (phi - 1.0)
    out = []
    for n in N:
        g = rng.gamma(a0 * h)
        out.append(rng.multinomial(int(n), g / g.sum()))
    return np.array(out, float)


def mitosis24(m):
    return float(100 * m[33] / m.sum())


def generadores(Bs):
    real = {d: np.asarray(Bs.oc['cuentas'][(d, 24)], float) for d in ('ICp', 'ICn')}
    return {k: v.sum(1) for k, v in real.items()}, {k: float(stored.phi_pearson(v)) for k, v in real.items()}


def main():
    Bs = Base()
    Ntot, PHI = generadores(Bs)
    verdades = []
    for t, (nom, pal, hdv) in enumerate(VERDADES):
        pt, ht = Bs.par(*pal), Bs.hold(*hdv)
        hp, hn = Bs.h(Bs.mp[:, pt], Bs.s_v, Bs.Kxp), Bs.h(Bs.mn[:, ht], Bs.s_v, Bs.Kxn)
        verdad = dict(sitio_c=SITIO_V[0], sitio_sd=SITIO_V[1], palbo_mu=pal[0], palbo_sd=pal[1], hold_media=hdv[1], hold_forma=hdv[0])
        ver = dict(nombre=nom, palbo=list(pal), hold=list(hdv), hold_sd_h=hdv[1] / np.sqrt(hdv[0]), destinos=Bs.destinos(Bs.Pz[pt]),
                   mitosis24=mitosis24(Bs.mn[:, ht]), replicas=[])
        for r in range(N_REP):
            rng = np.random.default_rng([SEMILLA, t, r])
            Cp = pozos(rng, hp, Ntot['ICp'], PHI['ICp'])
            Cn = pozos(rng, hn, Ntot['ICn'], PHI['ICn'])
            if r == 0:
                ver['datos_juego_0'] = dict(ICp=Cp.astype(int).tolist(), ICn=Cn.astype(int).tolist())
            a = ajustar(Bs, Cp, Cn)
            p, hd, iv = a['p'], a['hd'], intervalos(Bs, a)
            ver['replicas'].append(dict(mu=float(Bs.MU[p]), sd=float(Bs.SG[p]), hold=[float(Bs.hk[hd]), float(Bs.hm[hd])],
                                        hold_sd_h=float(Bs.hm[hd] / np.sqrt(Bs.hk[hd])), destinos=Bs.destinos(Bs.Pz[p]),
                                        mitosis24=mitosis24(Bs.mn[:, hd]), cubre={k: lo <= verdad[k] <= hi for k, (lo, hi) in iv.items()}))
        R = ver['replicas']
        ver['cobertura'] = {k: float(np.mean([x['cubre'][k] for x in R])) for k in verdad}
        ver['mediana'] = dict(mu=float(np.median([x['mu'] for x in R])), sd=float(np.median([x['sd'] for x in R])),
                              hold_media=float(np.median([x['hold'][1] for x in R])), hold_sd_h=float(np.median([x['hold_sd_h'] for x in R])),
                              destinos=[float(np.median([x['destinos'][k] for x in R])) for k in range(3)],
                              mitosis24=float(np.median([x['mitosis24'] for x in R])))
        verdades.append(ver)
    dif = lambda f: float(max(abs(f(v)) for v in verdades))
    resumen = dict(cobertura_min_max=[min(min(v['cobertura'].values()) for v in verdades), max(max(v['cobertura'].values()) for v in verdades)],
                   mediana_menos_verdad_max=dict(palbo_mu=dif(lambda v: v['mediana']['mu'] - v['palbo'][0]), palbo_sd=dif(lambda v: v['mediana']['sd'] - v['palbo'][1]),
                                                 hold_media_min=60 * dif(lambda v: v['mediana']['hold_media'] - v['hold'][1]),
                                                 hold_sd_min=60 * dif(lambda v: v['mediana']['hold_sd_h'] - v['hold_sd_h']),
                                                 destinos_pp=max(dif(lambda v: v['mediana']['destinos'][k] - v['destinos'][k]) for k in range(3)),
                                                 mitosis24_pp=dif(lambda v: v['mediana']['mitosis24'] - v['mitosis24'])))
    K, S = np.asarray(Bs.Kxn, float), np.asarray(Bs.KsU[Bs.s_v], float)
    bins_18_21 = dict(retenidas_en_mitosis=float(100 * K[17:21].sum() / K.sum()), sitio_de_reposo=float(100 * S[17:21].sum() / S.sum()))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'results.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(verdades=verdades, resumen=resumen, bins_18_21_pct=bins_18_21), f, indent=1)


if __name__ == '__main__':
    main()
