import os
import json
import argparse
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import population_model as model
import axis_reading as reading
import nocodazole_routes as routes
import stored_events as stored
import division_times as ev

ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'results', 'numerical_checks')
with open(os.path.join(ROOT, 'results', 'joint_fit', 'model.json'), encoding='utf-8') as _f:
    _IV = json.load(_f)['intervalos']  # kappa and the six estimates of the final model (fit_joint_model)
KAPPA = _IV['kappa']['mejor']
FINAL = dict(sitio=(_IV['sitio_c_pi']['mejor'], _IV['sitio_sd_pi']['mejor']), mu=_IV['palbo_mu']['mejor'], sd=_IV['palbo_sd']['mejor'],
             hold=(int(round(_IV['hold_forma']['mejor'])), _IV['hold_media_h']['mejor']))
assert abs(KAPPA - model.VARIANTES[model.FINAL]['kappa']) < 1e-12
KS = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 32)
NC = reading.NC


class Noco:
    def __init__(self, Mn, A, Od):
        self.Mn, self.A, self.Od = Mn, A, Od
        H, U, Bc = reading.noco_base(Mn.F, A, 24.0, KAPPA, Od, Mn.rho)
        self.H, self.Ht = H, np.ascontiguousarray(H.transpose(2, 0, 1))
        self.PU, self.PB = model.proy(U, Mn.Pz, Mn.Um), model.proy(Bc, Mn.Pz, Mn.Um)

    def masas(self, hd):
        Mn = self.Mn
        Sv = routes.supervivencia(*hd)
        Rr = reading.lectura_salida(Sv, self.A[0], KAPPA, self.Od, Mn.rho)
        Sl = np.matmul(Rr, self.Ht).transpose(1, 2, 0)
        Mh = np.tensordot(Sv, self.H, axes=(0, 0))
        PS_, PM = model.proy(Sl, Mn.Pz, Mn.Um), model.proy(Mh, Mn.Pz, Mn.Um)
        m = np.empty((NC, Mn.Pz.shape[0]))
        m[:31] = (self.PU + PS_)[:, :, 0]
        m[30] += self.PB[2][:, 0]
        m[31], m[32], m[33] = self.PB[0][:, 0], self.PB[1][:, 0], PM[:, 0]
        return m


class Base:
    def __init__(self, var=None):
        self.var = var or model.VARIANTES[model.FINAL]
        self.Dt = Dt = model.datos(self.var)
        self.Mp = model.Modelo(model.TAGP, self.var, Dt)
        self.Mn = model.Modelo(model.TAGN, self.var, Dt)
        malla = np.array(Dt['malla'])
        self.Ks, self.sitios = Dt['KsU'], np.array([malla[Dt['inv'] == u][0] for u in range(Dt['KsU'].shape[0])])
        self.E0, self.F0, self.Pz0 = dict(self.Mp.E), dict(self.Mn.F), self.Mp.Pz.copy()
        self.Od = Dt['Od']
        Cp, Cn = model.dato(Dt, 'ICp', 24), model.dato(Dt, 'ICn', 24)
        self.n24p, self.n24n = Cp.sum(0), Cn.sum(0)
        self.phip, self.phin = float(stored.phi_pearson(Cp)), float(stored.phi_pearson(Cn))

    def celdas(self, sel):
        E, F = dict(self.E0), dict(self.F0)
        for k in ('tds', 'a0', 't0'):
            E[k] = self.E0[k][sel]
        E['w0'] = self.E0['w0'][sel] / self.E0['w0'][sel].sum()
        for k in ('a0', 'tM', 'copio'):
            F[k] = np.asarray(self.F0[k])[sel]
        F['w0'] = np.asarray(self.F0['w0'])[sel] / np.asarray(self.F0['w0'])[sel].sum()
        F['w'] = np.broadcast_to(F['w0'][:, None], F['tM'].shape).copy()
        self.Mp.E, self.Mn.F, self.Mp.Pz = E, F, self.Pz0

    def nodos(self, selz):
        E = dict(self.E0)
        E['tds'], E['z'] = self.E0['tds'][:, selz], self.E0['z'][selz]
        self.Mp.E, self.Mn.F = E, self.F0
        self.Mp.Pz = ev.normal_en_z(E['z'], self.Mp.MU, self.Mp.SG)

    def preparar_J(self):
        self.Q = reading.palbo_persistente(self.Mp.E, 24.0, KAPPA, self.Od, self.Mp.rho)
        self.NB = Noco(self.Mn, self.Dt['A'], self.Od)

    def J(self, c, w, mu, sd, k, media):
        Ks = model.nucleo_sitio(c, w, self.Dt['e'])[None]
        Pz = ev.normal_en_z(self.Mp.E['z'], mu, sd)
        m = model.proy(self.Q, Pz, self.Mp.Um)[:, :, 0]
        Dp = model.desv_celdas(m, Ks, self.Od['K_M'], self.n24p, self.Dt)[0, 0] / self.phip
        mn = self.NB.masas((float(k), float(media)))
        Dn = model.desv_celdas(mn, Ks, self.Od['K_held'], self.n24n, self.Dt)[0, 0] / self.phin
        return float(Dp + Dn)

    def J_final(self):
        self.preparar_J()
        c, w = FINAL['sitio']
        return self.J(c, w, FINAL['mu'], FINAL['sd'], FINAL['hold'][0], FINAL['hold'][1])

    def refit(self):
        Mp, Mn, Dt, Od, Ks = self.Mp, self.Mn, self.Dt, self.Od, self.Ks
        Q = reading.palbo_persistente(Mp.E, 24.0, KAPPA, Od, Mp.rho)
        m = model.proy(Q, Mp.Pz, Mp.Um)[:, :, 0]
        D = model.desv_celdas(m, Ks, Od['K_M'], self.n24p, Dt) / self.phip
        JP, IP = D.min(1), D.argmin(1)
        NB = Noco(Mn, Dt['A'], Od)
        JN = np.empty((len(Mn.holds), Ks.shape[0]))
        for ih, hd in enumerate(Mn.holds):
            JN[ih] = model.desv_celdas(NB.masas(hd), Ks, Od['K_held'], self.n24n, Dt)[:, 0] / self.phin
        Jn_s = JN.min(0)
        J = JP + Jn_s
        s = int(np.argmin(J))
        par, ih = int(IP[s]), int(np.argmin(JN[:, s]))
        return dict(J=float(J[s]), sitio=self.sitios[s].tolist(), mu=float(Mp.MU[par]), sd=float(Mp.SG[par]), hold=list(Mn.holds[ih]))


def instalar(sufijos, eje):
    stored._CACHE.clear()
    ev._OMITIDA.clear()
    for drug in ('ICp', 'ICn'):
        partes = [stored.cargar(os.path.join(stored.INTER, 'DivisionEvents%s_%s.mat' % (s, drug))) for s in sufijos]
        clave = np.concatenate([p['t0'] if eje == 0 else p['z'] for p in partes])
        orden = np.argsort(clave, kind='stable')
        D = dict(partes[0])
        for k in ('td', 'fin', 'carry', 'hpk'):
            D[k] = np.take(np.concatenate([p[k] for p in partes], axis=eje), orden, axis=eje)
        D['t0' if eje == 0 else 'z'] = clave[orden]
        stored._CACHE[drug] = D


def guardar(bloque, valor):
    with open(os.path.join(OUT, '%s.json' % bloque), 'w', encoding='utf-8') as f:
        json.dump(valor, f, indent=1, default=float)


def bloque_cascada(n=40, semilla=978):
    from scipy.optimize import minimize
    from scipy.stats import qmc
    B = Base()
    jf = B.J_final()
    lo = np.array([1.30, 0.08, -0.60, 0.05, np.log(8.0), 15.0])
    hi = np.array([1.40, 0.15, 0.60, 1.00, np.log(1024.0), 22.0])
    f = lambda th: B.J(th[0], th[1], th[2], th[3], np.exp(th[4]), th[5])
    starts = qmc.scale(qmc.LatinHypercube(d=lo.size, seed=semilla).random(n), lo, hi)
    res = []
    for x0 in starts:
        r = minimize(f, x0, method='Nelder-Mead', bounds=list(zip(lo, hi)), options=dict(maxfev=4000, xatol=1e-4, fatol=1e-4, adaptive=True))
        res.append(dict(J0=float(f(x0)), J=float(r.fun), x=r.x.tolist()))
    guardar('multistart', dict(J_rejilla=jf, arranques=res))


def bloque_celdas():
    instalar(('', '_cells_finer', '_cells_finest'), 0)
    B = Base()
    orden = np.argsort(B.E0['a0'])
    out = dict(puntos=[])
    for k in KS:
        for off in range(min(k, 4)):
            sel = np.sort(orden[off::k])
            B.celdas(sel)
            fila = dict(offset=off, n=int(sel.size), J_fijo=B.J_final())
            if off == 0:
                fila['refit'] = B.refit()
            out['puntos'].append(fila)
    guardar('virtual_cells', out)


def bloque_nodos():
    instalar(('', '_nodes_finer', '_nodes_finest'), 1)
    B = Base()
    J = B.E0['z'].size
    out = dict(puntos=[])
    for k in KS:
        sel = np.arange(0, J, k)
        if sel[-1] != J - 1:
            sel = np.append(sel, J - 1)
        B.nodos(sel)
        out['puntos'].append(dict(n=int(sel.size), J_fijo=B.J_final(), refit=B.refit()))
    guardar('sensitivity_nodes', out)


def bloque_velocidad():
    var0 = model.VARIANTES[model.FINAL]
    r24, PASO = model._r24, model.PASO_RHO
    out = dict(puntos=[])
    for n in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64):
        if n == 1:
            rho = (r24, r24 + 1e-9, 1.0)
        else:
            paso = 15.0 * PASO / (n - 1)
            rho = (r24 - 7.5 * PASO, r24 + 7.5 * PASO + 0.5 * paso, paso)
        B = Base(dict(var0, rho=rho, caja=n))
        out['puntos'].append(dict(n=n, J_fijo=B.J_final(), refit=B.refit()))
    guardar('speed_nodes', out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--block', choices=['multistart', 'virtual_cells', 'sensitivity_nodes', 'speed_nodes'], required=True)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    {'multistart': bloque_cascada, 'virtual_cells': bloque_celdas, 'sensitivity_nodes': bloque_nodos, 'speed_nodes': bloque_velocidad}[a.block]()


if __name__ == '__main__':
    main()
