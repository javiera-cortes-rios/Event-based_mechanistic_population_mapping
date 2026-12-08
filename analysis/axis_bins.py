import os
import json
import numpy as np

import population_model as model


def main():
    Dt = model.datos(model.VARIANTES[model.FINAL])
    ang = Dt['Od']['ang_ref']
    e = np.asarray(Dt['e'], float).ravel() / np.pi
    res = dict(tabla_C=dict(bordes_pi=e.round(4).tolist(), celdas_por_casilla=np.bincount(model.reading.K.tabla_de(ang)(ang), minlength=model.B).tolist()))
    with open(os.path.join(model.DOCS, 'axis_bins.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
