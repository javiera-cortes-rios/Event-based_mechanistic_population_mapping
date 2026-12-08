import os
import numpy as np
from scipy.io import savemat

import population_model as model
from population_model import ev, routes, stored

NIVELES = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
POR_NIVEL, SEMILLA = 5, 20261114
K_NOCO = 10.0 ** -1.2 / (1.0 / 0.05 - 1.0)
N_RHO = 89


def efecto(d, z):
    if d == 'ICp':
        return 1.0 / (1.0 + 10.0 ** z)
    s = 10.0 ** z / K_NOCO
    return s / (1.0 + s)


def main():
    A, _ = ev.fronteras()
    rho24 = model.T_ODE / (2.0 * np.pi)
    rng = np.random.default_rng(SEMILLA)
    out = dict(niveles=np.array(NIVELES))
    for d in ('ICp', 'ICn'):
        E = ev.cargar(d, A)
        ef = efecto(d, E['z'])
        js = [int(np.argmin(np.abs(ef - e))) for e in NIVELES]
        i = rng.choice(E['t0'].size, size=POR_NIVEL * len(js))
        rng.choice(N_RHO, size=POR_NIVEL * len(js))
        j = np.repeat(js, POR_NIVEL)
        out['%s_dib_t0' % d] = E['t0'][i]
        out['%s_dib_z' % d] = E['z'][j]
        out['%s_dib_rho' % d] = np.full(j.size, rho24)
        out['%s_dib_tM' % d] = routes.destinos(stored.datos('ICn'), A)['tM'][i, j] if d == 'ICn' else np.full(j.size, np.inf)
    savemat(os.path.join(model.DOCS, 'fig1b_data.mat'), out)


if __name__ == '__main__':
    main()
