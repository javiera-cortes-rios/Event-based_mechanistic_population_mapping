import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

import population_model as model

OUT = os.path.join(model.DOCS, 'joint_fit')
VN, TAGP, TAGN = model.FINAL, model.TAGP, model.TAGN


def perfil(x, y, Jmin):
    x, y = np.asarray(x, float), np.asarray(y, float)
    xs = np.unique(x)
    yy = np.array([y[x == v].min() for v in xs])
    ok = yy <= Jmin + 3.84
    return dict(mejor=float(xs[int(yy.argmin())]), ic=[float(xs[ok].min()), float(xs[ok].max())], x=xs.tolist(), dJ=(yy - Jmin).tolist())


def cargar(vnom):
    P = np.load(model.ruta(vnom, TAGP + '_perfiles') + '.npz')
    N = np.load(model.ruta(vnom, TAGN + '_perfiles') + '.npz')
    return P, N, P['Dmin'].astype(float) / float(P['phi']), N['Dh'].astype(float) / float(N['phi'])


def intervalos(vnom):
    P, N, Gp, Dh = cargar(vnom)
    fp = float(P['phi'])
    Gn = Dh.min(2)
    J = Gp + Gn
    Jmin = float(J.min())
    malla, inv = P['malla'], P['inv']
    sitio = J[inv].min(1)
    Jh = (Gp[:, :, None] + Dh).min(axis=(0, 1))
    return dict(sitio_c_pi=perfil(malla[:, 0], sitio, Jmin), sitio_sd_pi=perfil(malla[:, 1], sitio, Jmin),
                palbo_mu=perfil(P['mus'], (P['P_mu'].astype(float) / fp + Gn[:, None, :]).min(axis=(0, 2)), Jmin),
                palbo_sd=perfil(P['sgs'], (P['P_sg'].astype(float) / fp + Gn[:, None, :]).min(axis=(0, 2)), Jmin),
                hold_media_h=perfil(N['holds'][:, 1], Jh, Jmin), hold_forma=perfil(N['holds'][:, 0], Jh, Jmin))


def parametros(vnom):
    with open(model.ruta(vnom, 'plan') + '.json', encoding='utf-8') as f:
        plan = json.load(f)
    r = int(np.load(model.ruta(vnom, 'plan') + '.npz')['P|' + TAGP][0][1])
    return dict(J=plan['J'], Jp=plan['Jp'], Jn=plan['Jn'], ciclo_h=float(model.horas_ciclo(cargar(vnom)[0]['vel'][r])))


def main():
    os.makedirs(OUT, exist_ok=True)
    filas = []
    for k in model.KAPPAS:
        vnom = 'kappa_%04d' % int(round(10000 * k))
        for tag in (TAGP, TAGN):
            model.paso_perfiles(tag, vnom)
        _, _, Gp, Dh = cargar(vnom)
        filas.append(dict(kappa=k, J=float((Gp + Dh.min(2)).min())))
    k_min = min(filas, key=lambda x: x['J'])['kappa']
    if abs(k_min - model.VARIANTES[VN]['kappa']) > 1e-12:
        raise SystemExit('population_model.FINAL (%s) is not the minimum of the kappa profile (%.4f): set FINAL to that variant' % (VN, k_min))
    model.paso_juntar12(VN)
    for tag in (TAGP, TAGN):
        model.paso_miembros(tag, VN)
    iv = intervalos(VN)
    j0 = min(x['J'] for x in filas)
    dentro = [x['kappa'] for x in filas if x['J'] <= j0 + 3.84]
    iv['kappa'] = dict(mejor=min(filas, key=lambda x: x['J'])['kappa'], ic=[min(dentro), max(dentro)], x=[x['kappa'] for x in filas], dJ=[x['J'] - j0 for x in filas])
    with open(os.path.join(OUT, 'model.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(parametros=parametros(VN), intervalos=iv), f, indent=1)


if __name__ == '__main__':
    main()
