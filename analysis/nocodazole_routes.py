import os
import numpy as np
from scipy.io import loadmat
from scipy.special import gammaincc

HERE = os.path.dirname(os.path.abspath(__file__))
import division_times as ev

ROOT = os.path.dirname(HERE)
DOCS = os.path.join(ROOT, 'results')
RAW = ROOT
DS, NS = 0.25, 192


def cargar_dato():
    MK = [str(x[0]) for x in np.ravel(loadmat(os.path.join(RAW, 'markers_MCF10a.mat'))['markers'])]
    IW = np.asarray(loadmat(os.path.join(RAW, 'Indexes_MCF10a.mat'))['Indexes']).ravel().astype(int)
    XD = np.asarray(loadmat(os.path.join(RAW, 'dataset_MCF10a.mat'))['dataset'], float)
    return XD, IW // 100, IW % 100, {n: MK.index(n) for n in MK}


def destinos(D, A, L=0.5):
    a0 = np.asarray(D['t0'], float).ravel() / (2.0 * np.pi)
    w0 = 2.0 ** (-a0)
    w0 = w0 / w0.sum()
    cl0 = np.searchsorted(A, a0)
    tdf = np.minimum(np.where(ev.divisiones(D, L), D['td'], np.inf).min(axis=2), ev.division_omitida('ICn', L))
    tM = np.maximum(tdf - (1.0 - A[2]) * 2.0 * np.pi, 0.0)
    return dict(a0=a0, w0=w0, w=np.broadcast_to(w0[:, None], tM.shape).copy(), tM=tM, copio=np.broadcast_to((cl0 >= 1)[:, None], tM.shape))


def supervivencia(k, media, ds=DS, ns=NS):
    s = (np.arange(ns) + 0.5) * ds
    return gammaincc(k, s * k / media)
