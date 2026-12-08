import os
import sys
import json
import numpy as np
from scipy.optimize import minimize

import synthetic_recovery as synth

ev, B, PISO = synth.ev, synth.B, synth.PISO
OUT = os.path.join(synth.model.DOCS, 'synthetic_two_groups')
PAL2 = [(0.7, -0.2, 0.10), (0.3, 0.45, 0.10)]
HOLD2 = [(0.5, 256.0, 15.5), (0.5, 256.0, 21.5)]
GRUPOS = {'control': (0, ('palbo', 'noco')), 'palbo': (9, ('palbo',)), 'noco': (11, ('noco',))}
MU_LIM, SD_LIM = (-0.60, 0.60), (0.05, 1.00)
ARRANQUES = [(pi, mu1, s_, mu2, s_) for pi in (0.2, 0.5, 0.8) for mu1 in (-0.5, -0.25, 0.0) for mu2 in (0.15, 0.35, 0.55) for s_ in (0.1, 0.3)]
W = np.round(np.arange(0.05, 0.951, 0.05), 2)
KS_G = (8, 16, 32, 64, 128, 256, 512, 1024)
MEDIAS_G = tuple(15.0 + 0.5 * i for i in range(15))
UMBRAL = 7.81


class Base2(synth.Base):
    def __init__(self):
        super().__init__()
        self.Mp.Pz = np.eye(self.z.size)
        self.mz = self.Mp.masas((24,))[24][0][:, :, 0]

    def D1(self, m, n, Kx):
        tot = m.sum()
        base = np.maximum(m[:B] + m[31] * self.oc['K_C'] + m[32] * self.oc['K_G2'] + m[33] * Kx, PISO * tot)
        L0 = np.log(base)
        nz = n > 0
        c0 = float((n[nz] * np.log(n[nz] / n.sum())).sum())
        a0 = n @ L0 - n.sum() * np.log(tot)
        return 2.0 * (c0 - (a0 + (np.log(base[None, :] + m[30] * self.KsU) - L0[None, :]) @ n))


def pz_mezcla(Bs, pi, mu1, s1, mu2, s2):
    return pi * ev.normal_en_z(Bs.z, mu1, s1)[0] + (1.0 - pi) * ev.normal_en_z(Bs.z, mu2, s2)[0]


def m_hold2(Bs, comps):
    return sum(w * Bs.mn[:, Bs.hold(k, m)] for w, k, m in comps)


def ajustar_palbo2(Bs, n, phip, Gn, mu0, sd0):
    def J_de(pz):
        J = Bs.D1(Bs.mz @ pz, n, Bs.Kxp) / phip + Gn
        return float(J.min())

    def objetivo(th):
        pi = 1.0 / (1.0 + np.exp(-th[0]))
        mu1, mu2, s1, s2 = th[1], th[3], np.exp(th[2]), np.exp(th[4])
        if not (MU_LIM[0] <= mu1 <= MU_LIM[1] and MU_LIM[0] <= mu2 <= MU_LIM[1] and SD_LIM[0] <= s1 <= SD_LIM[1] and SD_LIM[0] <= s2 <= SD_LIM[1]):
            return 1e9
        return J_de(pz_mezcla(Bs, pi, mu1, s1, mu2, s2))

    mejor = None
    for pi, mu1, s1, mu2, s2 in [(0.5, mu0, sd0, mu0, sd0)] + ARRANQUES:
        th0 = np.array([np.log(pi / (1 - pi)), mu1, np.log(s1), mu2, np.log(s2)])
        r = minimize(objetivo, th0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=4000, maxfev=6000))
        if mejor is None or r.fun < mejor.fun:
            mejor = r
    th = mejor.x
    pi = float(1.0 / (1.0 + np.exp(-th[0])))
    c = sorted([(pi, float(th[1]), float(np.exp(th[2]))), (1 - pi, float(th[3]), float(np.exp(th[4])))], key=lambda t: t[1])
    pz = pz_mezcla(Bs, c[0][0], c[0][1], c[0][2], c[1][1], c[1][2])
    return dict(J=J_de(pz), comps=[list(t) for t in c], pz=pz)


def barrido(Bs, f, n, phin, Gp):
    M = (W[None, :, None] * Bs.mn[:, f][:, None, None] + (1.0 - W)[None, :, None] * Bs.mn[:, None, :]).reshape(Bs.mn.shape[0], -1)
    J = (Gp[:, None] + Bs.tabla_D(M, n, Bs.Kxn) / phin).min(0)
    i = int(J.argmin())
    return float(J[i]), float(W[i // Bs.mn.shape[1]]), int(i % Bs.mn.shape[1])


def ajustar_noco2(Bs, n, phin, Gp, Jhold):
    gi = [Bs.hold(k, m) for k in KS_G for m in MEDIAS_G]
    pares = np.array([(gi[i], gi[j]) for i in range(len(gi)) for j in range(i + 1, len(gi))])
    Jg, best = np.inf, None
    for c0 in range(0, len(pares), 700):
        P = pares[c0:c0 + 700]
        M = (W[None, None, :] * Bs.mn[:, P[:, 0]][:, :, None] + (1.0 - W)[None, None, :] * Bs.mn[:, P[:, 1]][:, :, None]).reshape(Bs.mn.shape[0], -1)
        J = (Gp[:, None] + Bs.tabla_D(M, n, Bs.Kxn) / phin).min(0)
        i = int(J.argmin())
        if J[i] < Jg:
            Jg, best = float(J[i]), (int(P[i // W.size, 0]), float(W[i % W.size]), int(P[i // W.size, 1]))
    mejor = None
    for f in (best[0], best[2], int(Jhold.argmin())):
        Jc, cur = (Jg, best) if f != int(Jhold.argmin()) else (np.inf, None)
        for _ in range(12):
            J, w, j = barrido(Bs, f, n, phin, Gp)
            if J > Jc - 1e-9:
                break
            Jc, cur = J, (f, w, j)
            f = j
        if mejor is None or Jc < mejor[0]:
            mejor = (Jc, cur)
    Jc, (f, w, j) = mejor
    comps = sorted([(w, float(Bs.hk[f]), float(Bs.hm[f])), (1.0 - w, float(Bs.hk[j]), float(Bs.hm[j]))], key=lambda t: t[2])
    return dict(J=Jc, comps=[list(t) for t in comps], m=w * Bs.mn[:, f] + (1.0 - w) * Bs.mn[:, j])


def main(grupo):
    t_idx, que = GRUPOS[grupo]
    Bs = Base2()
    Ntot, PHI = synth.generadores(Bs)
    pv, hv = Bs.par(*synth.PAL_V), Bs.hold(*synth.HOLD_V)
    pz_t = pz_mezcla(Bs, *PAL2[0], *PAL2[1][1:]) if grupo == 'palbo' else Bs.Pz[pv]
    m_p = Bs.mz @ pz_t if grupo == 'palbo' else Bs.mp[:, pv]
    m_n = m_hold2(Bs, HOLD2) if grupo == 'noco' else Bs.mn[:, hv]
    hp, hn = Bs.h(m_p, Bs.s_v, Bs.Kxp), Bs.h(m_n, Bs.s_v, Bs.Kxn)
    ver = dict(palbo=PAL2 if grupo == 'palbo' else [(1.0,) + synth.PAL_V], hold=HOLD2 if grupo == 'noco' else [(1.0,) + synth.HOLD_V],
               destinos=Bs.destinos(pz_t), mitosis24=synth.mitosis24(m_n), replicas=[])
    for r in range(synth.N_REP):
        rng = np.random.default_rng([synth.SEMILLA, t_idx, r])
        Cp = synth.pozos(rng, hp, Ntot['ICp'], PHI['ICp'])
        Cn = synth.pozos(rng, hn, Ntot['ICn'], PHI['ICn'])
        if r == 0:
            ver['datos_juego_0'] = dict(ICp=Cp.astype(int).tolist(), ICn=Cn.astype(int).tolist())
        a = synth.ajustar(Bs, Cp, Cn)
        rep = {}
        if 'palbo' in que:
            r2 = ajustar_palbo2(Bs, Cp.sum(0), a['phi_p'], a['Gn'], Bs.MU[a['p']], Bs.SG[a['p']])
            rep['palbo2'] = dict(dJ=a['J'] - r2['J'], comps=r2['comps'], destinos=Bs.destinos(r2['pz']))
        if 'noco' in que:
            r3 = ajustar_noco2(Bs, Cn.sum(0), a['phi_n'], a['Gp'], (a['Gp'][:, None] + a['Dn']).min(0))
            rep['noco2'] = dict(dJ=a['J'] - r3['J'], comps=r3['comps'], mitosis24=synth.mitosis24(r3['m']))
        ver['replicas'].append(rep)
    R = ver['replicas']
    ver['detectados'] = {k: int(sum(x[k]['dJ'] > UMBRAL for x in R)) for k in R[0]}
    if grupo == 'palbo':
        ver['ubicados'] = [int(sum(abs(x['palbo2']['comps'][i][0] - PAL2[i][0]) <= 0.1 and abs(x['palbo2']['comps'][i][1] - PAL2[i][1]) <= 0.1 for x in R))
                           for i in range(2)]
    if grupo == 'noco':
        ver['ubicados'] = int(sum(abs(c[0][2] - HOLD2[0][2]) <= 1.0 and abs(c[1][2] - HOLD2[1][2]) <= 1.0 and abs(c[0][0] - HOLD2[0][0]) <= 0.1
                                  for c in (x['noco2']['comps'] for x in R)))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'results_%s.json' % grupo), 'w', encoding='utf-8') as f:
        json.dump(ver, f, indent=1)


if __name__ == '__main__':
    main(sys.argv[1])
