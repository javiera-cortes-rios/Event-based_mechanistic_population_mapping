import os
import json
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import population_model as model

res = {}
for v in ('noco_maximal', 'noco_normal'):
    for tag in (model.TAGP, model.TAGN):
        model.paso_perfiles(tag, v)
    model.paso_juntar12(v)
    with open(model.ruta(v, 'plan') + '.json', encoding='utf-8') as f:
        P = json.load(f)
    res[v] = dict(J=P['J'], k=P['k'])
res['cambio_J'] = res['noco_normal']['J'] - res['noco_maximal']['J']
with open(os.path.join(model.DOCS, 'nocodazole_normal_sensitivity.json'), 'w', encoding='utf-8') as f:
    json.dump(res, f, indent=1)
