import os
import numpy as np
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
import measured_data as D

RAW = os.path.join(os.path.dirname(HERE), 'data')
DOCS = os.path.join(os.path.dirname(HERE), 'results')
B, TWO_PI = 30, 2.0 * np.pi
MG1, EDGES = 0.2288 * np.pi, np.linspace(0.0, TWO_PI, B + 1)
_C = {}


def wrap(x):
    x = np.mod(np.asarray(x, float), TWO_PI)
    x[x < 0] += TWO_PI
    return x


def angulo_sin_tratar():
    # Angle of the 12,000 untreated 24 h cells on the CMD circle: the stored angle with treated_angles.angulo, written by
    # untreated_angle.py.
    return np.asarray(np.load(os.path.join(DOCS, 'untreated_angle.npz'))['angulo'], float)


def tabla_de(ang_u):
    thetaRef = np.sort(np.asarray(ang_u, float) + TWO_PI, kind='stable')
    tRef = np.arange(thetaRef.size) / thetaRef.size * TWO_PI
    tMG1 = tRef[int(np.argmin(np.abs(thetaRef - MG1)))]
    th = wrap(thetaRef)
    o2 = np.argsort(th, kind='stable')
    th, tr = th[o2], tRef[o2]
    thU, inv = np.unique(np.round(th * 1e12) / 1e12, return_inverse=True)
    trU = np.bincount(inv, weights=tr) / np.bincount(inv)
    th0, thExt, trExt = thU[0], np.concatenate([thU, [thU[0] + TWO_PI]]), np.concatenate([trU, [trU[0] + TWO_PI]])

    def a_bin(theta):
        x = wrap(theta).copy()
        x[x < th0] += TWO_PI
        t = wrap(wrap(np.interp(x, thExt, trExt)) - tMG1)
        return np.clip(np.digitize(t, EDGES) - 1, 0, B - 1)
    return a_bin


def estados(X, cond, placa):
    b = D.base()
    I, U = b['I'], b['U']
    k = '%s %d h' % (D.CLAVE[cond], placa)
    d2, d4 = U['DNA'][k]['d2'], U['DNA'][k]['d4']
    hh = X[:, I['pHH3']] > U['pHH3'][str(placa)]
    rb = X[:, I['pRB']] > U['pRB']['umbral']
    c4 = X[:, I['DNA']] >= U['DNA'][k]['valle']
    ki = (X[:, I['Ki67-2']] - b['piso'][placa][0]) / b['piso'][placa][1]
    on = ki >= D.KI_BAJO
    M = hh & (c4 | rb | on)
    sub = ~M & ((X[:, I['DNA']] - d2) / (d4 - d2) < -0.5)
    return dict(M=M, rb=rb, c4=c4, on=on, ki=ki, sub=sub, ciclo=~M & rb & ~sub, parada=~M & ~rb & ~sub)


def cargar():
    if not _C:
        nombres = ['CMD_data_occ', 'CMD_data_occ_p', 'CMD_data_occ_n', 'dataset', 'Indexes', 'clust_channels_new', 'sorted_idcs_p24', 'sorted_idcs_n24']
        S = {placa: loadmat(os.path.join(RAW, f), squeeze_me=True, variable_names=nombres)
             for placa, f in ((24, 'workspaceCMDembedding_rng100.mat'), (48, 'workspaceCMDembedding_rng100_48h.mat'))}

        def unir(Sx, nombre):
            ds = np.asarray(Sx['dataset'], float)
            ch = np.asarray(Sx['clust_channels_new']).ravel().astype(int) - 1
            fila_de = {}
            for i, fila in enumerate(np.ascontiguousarray(ds[:, ch])):
                fila_de.setdefault(fila.tobytes(), i)
            filas = np.array([fila_de[fila.tobytes()] for fila in np.ascontiguousarray(np.asarray(Sx[nombre], float))])
            return ds[filas], np.asarray(Sx['Indexes']).ravel().astype(int)[filas] % 100

        X, w = unir(S[24], 'CMD_data_occ')
        _C[('untreated', 24)] = dict(X=X, pozo=w)
        for placa in (24, 48):
            for cond, nm in (('palbociclib', 'p'), ('nocodazole', 'n')):
                X, w = unir(S[placa], 'CMD_data_occ_%s' % nm)
                if placa == 24:
                    si = np.asarray(S[24]['sorted_idcs_%s24' % nm]).ravel().astype(int) - 1
                    X, w = X[si], w[si]
                _C[(cond, placa)] = dict(X=X, pozo=w)
    return _C
