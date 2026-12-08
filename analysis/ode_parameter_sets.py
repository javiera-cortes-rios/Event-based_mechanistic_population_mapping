import os
import json
import h5py
import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIR = os.path.join(ROOT, 'outputs', 'intermediate', 'ode_parameter_sets')


def conjuntos():
    with open(os.path.join(ROOT, 'results', 'ode_sets', 'stable_cycle_rule.json'), encoding='utf-8') as f:
        return [0] + json.load(f)['conservados']


def vector(pos):
    return os.path.join(DIR, 'OdeSet_P%04d.mat' % pos)


def escalas():
    per = float(loadmat(os.path.join(ROOT, 'results', 'ode_sets', 'ode_set_periods.mat'), variable_names=['perPub'])['perPub'].ravel()[0])
    c = {}
    for p in conjuntos():
        with h5py.File(vector(p), 'r') as h:
            c[p] = float(np.asarray(h['rec']['c']).ravel()[0]) * (2 * np.pi / per if p else 1.0)
    return c


def usar_juego(model, pos):
    model.stored.RUTA = lambda drug: os.path.join(DIR, 'DivisionEvents_P%04d_%s.mat' % (pos, drug))
    model.stored._CACHE.clear()
    model.ev._OMITIDA.clear()
