import os
import h5py
import numpy as np
from scipy.io import savemat

import ode_parameter_sets as sets


def main():
    Y = []
    for p in sets.conjuntos():
        with h5py.File(sets.vector(p), 'r') as h:
            Y.append(np.asarray(h['mapsK']['yRef'], float))
            if p == 0:
                T = np.asarray(h['mapsK']['tRef'], float).ravel()
    savemat(os.path.join(sets.ROOT, 'results', 'figS1_data.mat'),
            dict(Y=np.stack(Y), fraccion=T / T.max() * (999.0 / 1000.0),
                 nombres=np.array(['p21', 'Cyclin D', 'E2F (active)', 'Cyclin E', 'Cyclin A', 'Cyclin B'], dtype=object)))


if __name__ == '__main__':
    main()
