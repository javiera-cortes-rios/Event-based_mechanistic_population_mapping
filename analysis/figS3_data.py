import os
import json
import numpy as np
from scipy.io import savemat

DOCS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results')
CAMPOS = (('sitio_c_pi', 'c', 'J_c'), ('sitio_sd_pi', 'w', 'J_w'), ('palbo_mu', 'mu', 'J_mu'), ('palbo_sd', 'sg', 'J_sg'),
          ('hold_media_h', 'm', 'J_m'), ('hold_forma', 'k', 'J_k'), ('kappa', 'kappa', 'dJ_tot'))

with open(os.path.join(DOCS, 'joint_fit', 'model.json'), encoding='utf-8') as f:
    R = json.load(f)['intervalos']
savemat(os.path.join(DOCS, 'figS3_data.mat'), {c: np.asarray(R[clave][x], float) for clave, cx, cj in CAMPOS for c, x in ((cx, 'x'), (cj, 'dJ'))})
