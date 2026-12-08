import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import loadmat, savemat

HERE = os.path.dirname(os.path.abspath(__file__))
import measured_data as D
import measured_axis as K
import division_times as ev

ROOT = os.path.dirname(HERE)
DOCS, INTER = os.path.join(ROOT, 'results'), os.path.join(ROOT, 'outputs', 'intermediate')


def curvas_ode(A):
    E = ev.cargar('ICp', A)
    Yu = np.asarray(loadmat(os.path.join(INTER, 'OdeStates_ICp.mat'), squeeze_me=True)['Y0'], float)
    a0 = np.asarray(E['a0'], float)
    o = np.argsort(a0)
    Ye = (Yu - Yu.min(0)) / (Yu.max(0) - Yu.min(0))
    return 24.0 * a0[o], Ye[o][:, [0, 1, 3, 4, 5]]


def main():
    b = D.base()
    I, U = b['I'], b['U']
    X = np.asarray(K.cargar()[('untreated', 24)]['X'], float)
    e = K.estados(X, 'untreated', 24)
    viva = ~e['sub']
    X = X[viva]
    e = {k_: v_[viva] for k_, v_ in e.items()}
    estado = np.select([e['parada'], e['ciclo'] & ~e['c4'], e['ciclo'] & e['c4'], e['M']], [1, 2, 3, 4])
    A, comp = ev.fronteras()
    ode_h, ode_y = curvas_ode(A)
    prb, adn = X[:, I['pRB']], X[:, I['DNA']]
    savemat(os.path.join(DOCS, 'fig2_data.mat'),
            dict(prb=prb, dna=adn, estado=estado.astype(float), t_rb=float(U['pRB']['umbral']), dna_valle=float(U['DNA']['sin tratar 24 h']['valle']),
                 comp=comp, A=A, ode_h=ode_h, ode_y=ode_y, ode_nombres=np.array(['p21', 'Cyclin D', 'Cyclin E', 'Cyclin A', 'Cyclin B'], dtype=object),
                 lim_sc_dna=np.percentile(adn, [0.3, 99.7]), lim_sc_prb=np.percentile(prb, [0.3, 99.7])))


if __name__ == '__main__':
    main()
