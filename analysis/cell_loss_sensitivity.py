import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

import population_model as model

SUPERVIVENCIA = (1.0, 0.9, 0.8, 0.65, 0.5)
CLASES = {'held': [33], 'site': [30]}


def main():
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    M = model.Modelo(model.TAGN, var, Dt)
    u, R, ip, ih = (int(x) for x in np.load(model.ruta(model.FINAL, 'plan') + '.npz')['P|' + model.TAGN][0])
    r = M.masas((24, 48), pares=np.array([ip]), filas=np.array([R]), hd=M.holds[ih])
    Ks = Dt['KsU'][[u]]
    res = {}
    for esc, cl in CLASES.items():
        res[esc] = []
        for s in SUPERVIVENCIA:
            fila = dict(supervivencia=s)
            for hor in (24, 48):
                m = r[hor][0][:, :, 0].copy()
                tot = m.sum()
                m[cl] *= s ** (hor // 24)
                h = model.histo(m, Ks, M.Kx, Dt)[:, 0]
                n = model.dato(Dt, 'ICn', hor).sum(0)
                fila[str(hor)] = dict(quitado=float(1.0 - m.sum() / tot), H=float(model.reading.hellinger(h[:, None], n / n.sum())[0]), pico=float(h[18]),
                                      retenidas=float(100 * m[33, 0] / m.sum()))
            res[esc].append(fila)
    with open(os.path.join(model.DOCS, 'cell_loss_sensitivity.json'), 'w', encoding='utf-8') as f:
        json.dump({model.TAGN: res}, f, indent=1)


if __name__ == '__main__':
    main()
