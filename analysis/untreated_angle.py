import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from scipy.io import loadmat, savemat

import treated_angles as A

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAL = os.path.join(ROOT, 'results', 'untreated_angle')


def main():
    S = loadmat(os.path.join(A.RAW, 'workspaceCMDembedding_rng100.mat'), squeeze_me=True, variable_names=['CMD_data_occ', 'angle'])
    guardado = np.asarray(S['angle'], float).ravel()
    Z = A.znorm(np.asarray(S['CMD_data_occ'], float))
    n = Z.shape[0]
    D = np.empty((n, n))
    for i in range(0, n, 1500):
        D[i:i + 1500] = A.d2(Z[i:i + 1500], Z)
    XY = A.escalar(D)
    del D
    angulo, celdas = A.angulo(XY, guardado)
    dif = float(np.abs(A.angulo(XY)[0] - angulo).max())
    assert dif <= 1e-12, 'recomputed angle differs from the stored one by %g' % dif
    x0, y0, _ = A.pratt(XY)
    polar = np.arctan2(XY[:, 1] - y0, XY[:, 0] - x0)
    polar = np.where(polar > 0.0, polar - 2.0 * np.pi, polar)
    os.makedirs(os.path.dirname(SAL), exist_ok=True)
    np.savez_compressed(SAL + '.npz', angulo=angulo, angulo_guardado=guardado, angulo_polar=polar, celdas=celdas)
    savemat(SAL + '.mat', dict(angle=angulo[:, None], angle_stored=guardado[:, None], angle_polar=polar[:, None],
                               cells=(celdas + 1.0)[:, None]))
    print('untreated 24 h cells that take their polar angle (MATLAB numbering): %s of %d; recomputed angle against the stored one: '
          'largest difference %.3g' % ((celdas + 1).tolist(), n, dif))


if __name__ == '__main__':
    main()
