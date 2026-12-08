import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__))
import axis_reading as reading
from axis_reading import ev, routes, stored, B, NC, TWO_PI, PISO

ROOT = os.path.dirname(HERE)
DOCS, RAW = os.path.join(ROOT, 'results'), os.path.join(ROOT, 'data')
D_GRID = os.path.join(DOCS, 'kappa_grid')
MG1 = 0.2288 * np.pi
EPS_K = 1e-5
T_ODE = 2.0 * np.pi  # model time of one cycle of the estimated ODE set = 24 h (the drawn sets are scaled by 2 pi / perPub, ode_parameter_sets.escalas)
PASO_RHO = 1.3992 / 720.0
_r24 = T_ODE * 24.0 / (2 * np.pi * 24.0)
KAPPAS = tuple(round(0.70 + 0.0025 * i, 4) for i in range(101))  # step 0.0025, as the site centre and SD grids
BASE = dict(rho=(_r24 - 7.5 * PASO_RHO, _r24 + 7.5 * PASO_RHO + 1e-9, PASO_RHO), caja=16,
            cs=(1.30, 1.40), paso_cs=0.0025, ws=tuple(round(0.08 + 0.0025 * i, 4) for i in range(29)),
            mus_p=tuple(round(-0.60 + 0.0125 * i, 4) for i in range(97)), sgs_p=tuple(round(0.05 + 0.025 * i, 4) for i in range(39)),
            holds=tuple((k, round(15.0 + 0.125 * i, 3)) for k in (8, 12, 16, 24, 32, 48, 64, 96, 128, 256, 512, 1024) for i in range(57)))
VARIANTES = {'kappa_%04d' % int(round(10000 * k)): dict(BASE, kappa=k) for k in KAPPAS}
FINAL = 'kappa_8225'  # the minimum of the kappa profile (fit_joint_model stops if it is not)
VARIANTES['noco_maximal'] = dict(BASE, kappa=VARIANTES[FINAL]['kappa'], holds=tuple((k, round(16.0 + 0.125 * i, 3)) for k in (16, 32, 48, 64, 96, 128, 256) for i in range(45)))
VARIANTES['noco_normal'] = dict(VARIANTES['noco_maximal'], mus_n=tuple(round(-3.0 + 0.1 * i, 2) for i in range(66)), sgs_n=(0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0))
TAGP, TAGN = 'ICp_persistente', 'ICn_retenida'


def horas_ciclo(vel):
    return T_ODE * 24.0 / (2.0 * np.pi * np.asarray(vel, float))


def ruta(vnom, nombre):
    return os.path.join(D_GRID, '%s_%s' % (vnom, nombre))


def bordes_angulo(ang):
    a_bin = reading.K.tabla_de(ang)
    n = 400000
    th = MG1 + np.arange(n) * (TWO_PI / n)
    b = a_bin(th)
    e = np.zeros(B + 1)
    for k in range(B):
        i = np.where((b == k) & (np.roll(b, 1) == (k - 1) % B))[0]
        e[k] = th[i[0]]
    e[B] = e[0] + TWO_PI
    return e


def nucleo_sitio(c, w, e):
    k = np.diff(ndtr((e - c * np.pi) / (w * np.pi)))
    k[k < EPS_K] = 0.0
    return k / k.sum()


_D = {}


def datos(var):
    clave = json.dumps([var['cs'], var['paso_cs'], var['ws']])
    if clave not in _D:
        Od = reading.objetivo()
        e = bordes_angulo(Od['ang_ref'])
        cs = np.round(np.arange(var['cs'][0], var['cs'][1] + 1e-4, var['paso_cs']), 4)
        malla = [(float(c), float(w)) for c in cs for w in np.array(var['ws'], float)]
        Ks = np.array([nucleo_sitio(c, w, e) for c, w in malla])
        _, uni, inv = np.unique(np.round(Ks, 5), axis=0, return_index=True, return_inverse=True)
        _D[clave] = dict(Od=Od, A=ev.fronteras()[0], e=e, malla=malla, inv=np.asarray(inv).ravel(), KsU=Ks[uni])
    return _D[clave]


def dato(Dt, drug, hor):
    return Dt['Od']['cuentas'][(drug, hor)]


def histo(m, Ks, Kx, Dt):
    Od = Dt['Od']
    h = m[:B] + m[30][None] * Ks.T + m[31][None] * Od['K_C'][:, None] + m[32][None] * Od['K_G2'][:, None] + m[33][None] * Kx[:, None]
    h = np.maximum(h / h.sum(0, keepdims=True), PISO)
    return h / h.sum(0, keepdims=True)


def desv_celdas(mcol, Ksel, Kx, n, Dt):
    Od = Dt['Od']
    tot = mcol.sum(0)
    base = np.maximum(mcol[:B] + mcol[31][None] * Od['K_C'][:, None] + mcol[32][None] * Od['K_G2'][:, None] + mcol[33][None] * Kx[:, None], PISO * tot[None])
    L0 = np.log(base)
    c0 = float((n[n > 0] * np.log(n[n > 0] / n.sum())).sum())
    a0 = n @ L0 - n.sum() * np.log(tot)
    D = np.empty((Ksel.shape[0], mcol.shape[1]))
    for i, k in enumerate(Ksel):
        bs = np.where(k > 0)[0]
        D[i] = 2.0 * (c0 - (a0 + n[bs] @ (np.log(base[bs] + mcol[30][None] * k[bs][:, None]) - L0[bs])))
    return D


def proy(X, Pz, Um):
    if X.ndim == 2:
        return Pz @ X @ Um.T
    return np.tensordot(Pz, X @ Um.T, axes=(1, 1)).transpose(1, 0, 2)


class Modelo:
    def __init__(self, tag, var, Dt):
        self.tag, self.drug = tag, tag[:3]
        self.kappa = float(var['kappa'])
        self.A, self.Od = Dt['A'], Dt['Od']
        self.rho = np.round(np.arange(*var['rho']), 6)
        nb = int(var['caja'])
        nr = self.rho.size - nb + 1
        Um = np.zeros((nr, self.rho.size))
        for i in range(nr):
            Um[i, i:i + nb] = 1.0 / nb
        self.vel = np.array([float(self.rho[i:i + nb].mean()) for i in range(nr)])
        self.E = ev.cargar(self.drug, self.A)
        if self.drug == 'ICp':
            MU, SG = np.meshgrid(np.array(var['mus_p'], float), np.array(var['sgs_p'], float), indexing='ij')
            MU, SG = MU.ravel(), SG.ravel()
            Pz = ev.normal_en_z(self.E['z'], MU, SG)
            self.holds, self.Kx = [None], self.Od['K_M']
        else:
            if 'mus_n' in var:
                MU, SG = np.meshgrid(np.array(var['mus_n'], float), np.array(var['sgs_n'], float), indexing='ij')
                MU, SG = MU.ravel(), SG.ravel()
                Pz = ev.normal_en_z(self.E['z'], MU, SG)
            else:
                jz = int(np.argmax(self.E['z']))
                Pz = np.zeros((1, self.E['z'].size))
                Pz[0, jz] = 1.0
                MU, SG = np.array([float(self.E['z'][jz])]), np.array([0.0])
            self.holds, self.Kx = list(var['holds']), self.Od['K_held']
            self.F = routes.destinos(stored.datos('ICn'), self.A)
        self.MU, self.SG, self.Pz, self.Um = MU, SG, Pz, Um
        self._Q, self._base = {}, {}

    def masas(self, hors, pares=None, filas=None, hd=None, dt=np.float64):
        Pz = (self.Pz if pares is None else self.Pz[pares]).astype(dt)
        Um = (self.Um if filas is None else self.Um[filas]).astype(dt)
        out = {}
        if self.drug == 'ICp':
            for h in hors:
                if h not in self._Q:
                    self._Q[h] = reading.palbo_persistente(self.E, h, self.kappa, self.Od, self.rho)
                m = proy(self._Q[h].astype(dt), Pz, Um)
                out[h] = (m, np.stack([m[:31].sum(0), m[31], m[32], m[33]]))
            return out
        Sv = routes.supervivencia(*hd)
        R = reading.lectura_salida(Sv, self.A[0], self.kappa, self.Od, self.rho).astype(dt)
        for h in hors:
            if h not in self._base:
                H, U, Bc = reading.noco_base(self.F, self.A, h, self.kappa, self.Od, self.rho)
                self._base[h] = (H.astype(dt), U.astype(dt), Bc.astype(dt), np.ascontiguousarray(H.transpose(2, 0, 1)).astype(dt), {})
            H, U, Bc, Ht, fijo = self._base[h]
            clave = (None if pares is None else np.asarray(pares).tobytes(), None if filas is None else np.asarray(filas).tobytes())
            if clave not in fijo:
                fijo[clave] = (proy(U, Pz, Um), proy(Bc, Pz, Um))
            PU, PB = fijo[clave]
            Sl = np.matmul(R, Ht).transpose(1, 2, 0)
            Mh = np.tensordot(Sv.astype(dt), H, axes=(0, 0))
            PS, PM = proy(Sl, Pz, Um), proy(Mh, Pz, Um)
            m = np.empty((NC, Pz.shape[0], Um.shape[0]), dt)
            m[:31] = PU + PS
            m[30] += PB[2]
            m[31], m[32], m[33] = PB[0], PB[1], PM
            out[h] = (m, np.stack([PU.sum(0), PB[0] + PB[1], PM, PS.sum(0) + PB[2]]))
        return out


def predecir(M, Dt, filas):
    n = filas.shape[0]
    h, f = {24: np.zeros((n, B)), 48: np.zeros((n, B))}, {24: np.zeros((n, 4)), 48: np.zeros((n, 4))}
    for ih in np.unique(filas[:, 3]):
        q = np.where(filas[:, 3] == ih)[0]
        up, ip = np.unique(filas[q, 2], return_inverse=True)
        ur, ir = np.unique(filas[q, 1], return_inverse=True)
        out = M.masas((24, 48), pares=up, filas=ur, hd=M.holds[int(ih)])
        for hor in (24, 48):
            m, ff = out[hor]
            h[hor][q] = histo(m[:, ip, ir], Dt['KsU'][filas[q, 0]], M.Kx, Dt).T
            fx = ff[:, ip, ir]
            f[hor][q] = (fx / fx.sum(0, keepdims=True)).T
    return h[24], h[48], f[24], f[48]


def paso_perfiles(tag, vnom):
    var = VARIANTES[vnom]
    Dt = datos(var)
    M = Modelo(tag, var, Dt)
    Od = Dt['Od']
    C = dato(Dt, M.drug, 24)
    n = C.sum(0).astype(np.float64)
    c0 = float((n[n > 0] * np.log(n[n > 0] / n.sum())).sum())
    KsU = Dt['KsU']
    S, nR = KsU.shape[0], M.Um.shape[0]
    sup = [np.where(k > 0)[0] for k in KsU]

    def desv(m):
        tot = m.sum(0)
        base = m[:B] + m[31][None] * Od['K_C'][:, None, None] + m[32][None] * Od['K_G2'][:, None, None] + m[33][None] * M.Kx[:, None, None]
        base = np.maximum(base, PISO * tot[None])
        L0 = np.log(base)
        a0 = np.tensordot(n, L0, axes=(0, 0)) - n.sum() * np.log(tot)
        for s, bs in enumerate(sup):
            d = np.log(base[bs] + m[30][None] * KsU[s, bs][:, None, None]) - L0[bs]
            yield s, 2.0 * (c0 - (a0 + np.tensordot(n[bs], d, axes=(0, 0))))

    out = dict(vel=M.vel, phi=float(stored.phi_pearson(C)), malla=np.array(Dt['malla']), inv=Dt['inv'])
    if M.drug == 'ICp':
        m = M.masas((24,), dt=np.float32)[24][0]
        mus, sgs = np.unique(M.MU), np.unique(M.SG)
        P_mu, P_sg = np.empty((S, mus.size, nR), np.float32), np.empty((S, sgs.size, nR), np.float32)
        Dmin, ip = np.empty((S, nR), np.float32), np.empty((S, nR), np.int32)
        for s, D in desv(m):
            Dmin[s], ip[s] = D.min(0), D.argmin(0)
            D4 = D.reshape(mus.size, sgs.size, nR)
            P_mu[s], P_sg[s] = D4.min(1), D4.min(0)
        out.update(mus=mus, sgs=sgs, Dmin=Dmin, ip=ip, MU=M.MU, SG=M.SG, P_mu=P_mu, P_sg=P_sg)
    else:
        Dh = np.empty((S, nR, len(M.holds)), np.float32)
        ipn = np.zeros((S, nR, len(M.holds)), np.int32)
        for ih, hd in enumerate(M.holds):
            for s, D in desv(M.masas((24,), hd=hd, dt=np.float32)[24][0]):
                Dh[s, :, ih], ipn[s, :, ih] = D.min(0), D.argmin(0)
        out.update(Dh=Dh, ipn=ipn, holds=np.array(M.holds, float))
    os.makedirs(D_GRID, exist_ok=True)
    np.savez_compressed(ruta(vnom, tag + '_perfiles') + '.npz', **out)


def paso_juntar12(vnom):
    P = np.load(ruta(vnom, TAGP + '_perfiles') + '.npz')
    N = np.load(ruta(vnom, TAGN + '_perfiles') + '.npz')
    fp, fn = float(P['phi']), float(N['phi'])
    Gp = P['Dmin'].astype(float) / fp
    Gn, ihn = N['Dh'].min(2).astype(float) / fn, N['Dh'].argmin(2)
    J = Gp + Gn
    i, r = np.unravel_index(int(J.argmin()), J.shape)
    Jm = float(J[i, r])
    plan = dict(J=Jm, k=8 if 'mus_n' not in VARIANTES[vnom] else 10, Jp=float(Gp[i, r]), Jn=float(Gn[i, r]))
    arr = {'P|' + TAGP: np.array([[i, r, P['ip'][i, r], 0]], np.int64), 'P|' + TAGN: np.array([[i, r, N['ipn'][i, r, ihn[i, r]], ihn[i, r]]], np.int64)}
    for d, Gd, otro in (('p', Gp, Gn), ('n', Gn, Gp)):
        T = Jm + 3.84 - otro
        ii, rr = np.where(Gd <= T + 0.05)
        arr['C|' + d] = np.stack([ii, rr, T[ii, rr]], 1)
    with open(ruta(vnom, 'plan') + '.json', 'w', encoding='utf-8') as f:
        json.dump(plan, f, indent=1)
    np.savez_compressed(ruta(vnom, 'plan') + '.npz', **arr)


def paso_miembros(tag, vnom):
    var = VARIANTES[vnom]
    Dt = datos(var)
    arrp = np.load(ruta(vnom, 'plan') + '.npz')
    M = Modelo(tag, var, Dt)
    out = dict(pt=arrp['P|' + tag])
    out['pt_h24'], out['pt_h48'], out['pt_f24'], out['pt_f48'] = predecir(M, Dt, out['pt'])
    cel = arrp['C|' + ('p' if M.drug == 'ICp' else 'n')]
    Cw = dato(Dt, M.drug, 24)
    n24, phi = Cw.sum(0), float(stored.phi_pearson(Cw))
    rl = np.unique(cel[:, 1]).astype(int)
    S = {k_: [] for k_ in ('idx', 'D', 'h24', 'h48', 'f24', 'f48')}
    for ih, hd in enumerate(M.holds):
        res = M.masas((24, 48), filas=rl, hd=hd)
        (m24, f24), (m48, f48) = res[24], res[48]
        for j, r in enumerate(rl):
            c = cel[cel[:, 1] == r]
            us = c[:, 0].astype(int)
            Ksel = Dt['KsU'][us]
            D = desv_celdas(m24[:, :, j], Ksel, M.Kx, n24, Dt)
            ic, ipar = np.where(D / phi <= c[:, 2][:, None])
            if not ic.size:
                continue
            S['idx'].append(np.stack([us[ic], np.full(ic.size, r), ipar, np.full(ic.size, ih)], 1))
            S['D'].append(D[ic, ipar])
            S['h24'].append(histo(m24[:, ipar, j], Ksel[ic], M.Kx, Dt).T.astype(np.float32))
            S['h48'].append(histo(m48[:, ipar, j], Ksel[ic], M.Kx, Dt).T.astype(np.float32))
            S['f24'].append((f24[:, ipar, j] / f24[:, ipar, j].sum(0, keepdims=True)).T.astype(np.float32))
            S['f48'].append((f48[:, ipar, j] / f48[:, ipar, j].sum(0, keepdims=True)).T.astype(np.float32))
    out.update({k_: np.concatenate(v) for k_, v in S.items()})
    out['idx'] = out['idx'].astype(np.int64)
    np.savez_compressed(ruta(vnom, tag + '_miembros') + '.npz', **out)
