import os
import sys
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

import population_model as model
import ode_parameter_sets as sets

OUT = os.path.join(model.DOCS, 'envelope_distributions')


def filas(tag):
    pt = np.load(model.ruta(model.FINAL, 'plan') + '.npz')['P|' + tag]
    return np.concatenate([pt, np.load(model.ruta(model.FINAL, tag + '_miembros') + '.npz')['idx']], 0).astype(np.int64)


def main(trozo):
    var = model.VARIANTES[model.FINAL]
    Dt = model.datos(var)
    c = sets.escalas()
    F = {tag: filas(tag) for tag in (model.TAGP, model.TAGN)}
    os.makedirs(OUT, exist_ok=True)
    k, n = trozo
    for p in sets.conjuntos()[k::n]:
        for tag in (model.TAGP, model.TAGN):
            sets.usar_juego(model, p)
            M = model.Modelo(tag, var, Dt)
            M.rho = M.rho / c[p]
            h24, h48, f24, f48 = model.predecir(M, Dt, F[tag])
            np.savez_compressed(os.path.join(OUT, '%s_%s_P%04d.npz' % (model.FINAL, tag[:3], p)), h24=h24.astype(np.float32), h48=h48.astype(np.float32),
                                f24=f24.astype(np.float32), f48=f48.astype(np.float32))


if __name__ == '__main__':
    tr = sys.argv[sys.argv.index('--chunk') + 1] if '--chunk' in sys.argv else '0/1'
    main(tuple(int(x) for x in tr.split('/')))
