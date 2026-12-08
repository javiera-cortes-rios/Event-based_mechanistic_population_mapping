import os
import json
import numpy as np
from scipy.io import loadmat

D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'ode_sets')


def main():
    S = loadmat(os.path.join(D, 'ode_set_periods.mat'), squeeze_me=True, struct_as_record=False)
    pool = np.atleast_1d(S['Pool'])
    acept = np.arange(1, len(pool) + 1)[np.array([bool(p.converged) for p in pool])]
    orden = np.random.default_rng(20261122).permutation(acept)
    filas = [dict(pos=k + 1, q=int(i), perfil=str(pool[i - 1].name), fila=int(pool[i - 1].row), dchi2=float(pool[i - 1].dchi2),
                  c=float(pool[i - 1].per) / float(S['perPub'])) for k, i in enumerate(orden)]
    with open(os.path.join(D, 'ode_set_draw.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(orden=filas), f, indent=1)


if __name__ == '__main__':
    main()
