import os
import numpy as np
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
import division_times as ev
import nocodazole_routes as routes
import stored_events as stored
import measured_axis as K

ROOT = os.path.dirname(HERE)
DOCS, RAW = os.path.join(ROOT, 'results'), os.path.join(ROOT, 'data')
B, TWO_PI = 30, 2.0 * np.pi
DS, NS = routes.DS, routes.NS
NC = 34
PISO = 1e-12
COND = {'ICp': 'palbociclib', 'ICn': 'nocodazole'}


def orden_original(v, si):
    r_ = np.empty_like(v)
    r_[si] = v
    return r_


def objetivo():
    S24 = loadmat(os.path.join(RAW, 'workspaceCMDembedding_rng100.mat'), squeeze_me=True, variable_names=['sorted_idcs_p24', 'sorted_idcs_n24'])
    P = np.load(os.path.join(DOCS, 'treated_angles.npz'))
    C = K.cargar()
    ang = K.angulo_sin_tratar()
    eU = K.estados(C[('untreated', 24)]['X'], 'untreated', 24)
    tabla = K.tabla_de(ang[~eU['sub']])
    bU = tabla(ang)
    nuc = lambda m: np.bincount(bU[m], minlength=B) / m.sum()
    h_unc = np.bincount(bU[eU['parada']], minlength=B).astype(float)
    c0 = int(np.argmin(h_unc))
    out = dict(K_C=nuc(eU['ciclo'] & ~eU['c4']), K_G2=nuc(eU['ciclo'] & eU['c4']), K_M=nuc(eU['M']), c0=c0, cum=np.cumsum(np.roll(h_unc, -c0)) / h_unc.sum(),
               ang_ref=ang[~eU['sub']], cuentas={})
    for placa in (24, 48):
        for drug, cond in COND.items():
            c = C[(cond, placa)]
            e = K.estados(c['X'], cond, placa)
            pozo = np.asarray(c['pozo']).astype(int)
            if placa == 24:
                si = np.asarray(S24['sorted_idcs_%s24' % cond[0]]).ravel().astype(int) - 1
                e, pozo = {k_: orden_original(v, si) for k_, v in e.items()}, orden_original(pozo, si)
            b = tabla(np.asarray(P['angulo_%s_%d' % (cond, placa)], float))
            viva = ~e['sub']
            out['cuentas'][(drug, placa)] = np.array([np.bincount(b[viva & (pozo == w)], minlength=B) for w in np.unique(pozo)], float)
            if (drug, placa) == ('ICn', 24):
                out['K_held'] = np.bincount(b[e['M']], minlength=B) / e['M'].sum()
    return out


def rango(a, kappa, A1):
    return (1.0 - 2.0 ** (-kappa * np.asarray(a, float))) / (1.0 - 2.0 ** (-A1))


def destino(r, Od):
    idx = np.minimum(np.searchsorted(Od['cum'], r, side='right'), B - 1)
    return np.where(np.asarray(r) < 1.0, (Od['c0'] + idx) % B, 30)


def hellinger(h, p):
    ex = (slice(None),) + (None,) * (h.ndim - 1)
    return np.sqrt(np.maximum(0.0, 1.0 - np.sqrt(h * p[ex]).sum(0)))


def palbo_persistente(E, hor, kappa, Od, rho):
    tds, th, w0, a0 = E['tds'], E['th'], E['w0'], E['a0']
    A1 = 1.0 - th[2]
    M_, J = tds.shape[:2]
    Q = np.zeros((NC, J, rho.size))
    jj = np.broadcast_to(np.arange(J)[None, :], (M_, J))
    for kk in range(rho.size):
        Tm = TWO_PI * rho[kk] * hor / 24.0
        n, nxt = ev._siguiente(tds, Tm)
        cls = 3 - np.searchsorted(th, (nxt - Tm) / TWO_PI)
        ult = np.take_along_axis(tds, np.maximum(n - 1, 0)[:, :, None], 2)[:, :, 0]
        edad = np.where(n >= 1, (Tm - np.where(n >= 1, ult, 0.0)) / TWO_PI, a0[:, None] + Tm / TWO_PI)
        c = np.where(cls == 0, destino(rango(edad, kappa, A1), Od), 30 + cls)
        Q[:, :, kk] = np.bincount((c * J + jj).ravel(), weights=(w0[:, None] * 2.0 ** n).ravel(), minlength=NC * J).reshape(NC, J)
    return Q


def noco_base(F, A, hor, kappa, Od, rho):
    M_, J = F['tM'].shape
    Kn = rho.size
    dG2, dC = A[2] - A[1], A[1] - A[0]
    H, U, Bc = np.zeros((NS, J, Kn)), np.zeros((31, J, Kn)), np.zeros((3, J, Kn))
    jj = np.broadcast_to(np.arange(J)[None, :], (M_, J))
    w, tM, copio = F['w'], F['tM'], F['copio']
    for kk in range(Kn):
        Tm = TWO_PI * rho[kk] * hor / 24.0
        lleg = tM <= Tm
        s_h = np.where(lleg, (Tm - np.where(lleg, tM, 0.0)) * 24.0 / (TWO_PI * rho[kk]), 0.0)
        ib = np.clip((s_h / DS).astype(np.int64), 0, NS - 1)
        H[:, :, kk] = np.bincount((ib * J + jj)[lleg], weights=w[lleg], minlength=NS * J).reshape(NS, J)
        r_m = np.where(lleg, 0.0, (tM - Tm) / TWO_PI)
        nr = ~lleg
        nunca = nr & ~np.isfinite(r_m)
        fase = F['a0'][:, None] + Tm / TWO_PI
        nS, nG, n4 = nunca & copio & (fase < A[1]), nunca & copio & (fase >= A[1]) & (fase < A[2]), nunca & copio & (fase >= A[2])
        bajo = (nr & np.isfinite(r_m) & (r_m > dG2 + dC)) | (nunca & ~copio)
        c = destino(rango(fase, kappa, A[0]) * np.ones((1, J)), Od)
        U[:, :, kk] = np.bincount((c * J + jj)[bajo], weights=w[bajo], minlength=31 * J).reshape(31, J)
        Bc[0, :, kk] = (w * ((nr & (r_m > dG2) & (r_m <= dG2 + dC)) | nS)).sum(0)
        Bc[1, :, kk] = (w * ((nr & (r_m <= dG2)) | nG)).sum(0)
        Bc[2, :, kk] = (w * n4).sum(0)
    return H, U, Bc


def lectura_salida(Sv, A1, kappa, Od, rho):
    Sce = np.concatenate([np.ones(NS + 1), Sv])
    ib = np.arange(NS)
    R = np.zeros((rho.size, 31, NS))
    for kk in range(rho.size):
        r = rango((ib + 0.5) * DS * rho[kk] / 24.0, kappa, A1)
        u = np.where(r < 1.0, np.minimum(np.searchsorted(Od['cum'], r, side='right'), B - 1), B)
        ini = np.searchsorted(u, np.arange(B + 1), side='left')
        fin = np.searchsorted(u, np.arange(B + 1), side='right') - 1
        for t in range(B + 1):
            if fin[t] < ini[t]:
                continue
            R[kk, (Od['c0'] + t) % B if t < B else 30] += Sce[ib - fin[t] - 1 + NS + 1] - Sce[ib - ini[t] + NS + 1]
    return R
