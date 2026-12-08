import os
import json
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
import measured_axis as K

OUT = os.path.join(os.path.dirname(HERE), 'results', 'ki67')


def main():
    ang = K.angulo_sin_tratar()
    cu = K.cargar()[('untreated', 24)]
    e = K.estados(cu['X'], 'untreated', 24)
    viva, g1, ki = ~e['sub'], e['parada'], e['ki']
    b = K.tabla_de(ang[viva])(ang)
    pozo = np.asarray(cu['pozo']).astype(int)
    mayoria = [k + 1 for k in range(K.B) if (viva & g1 & (b == k)).sum() / max(1, (viva & (b == k)).sum()) > 0.5]
    corridas = [[mayoria[0]]]
    for x in mayoria[1:]:
        if x == corridas[-1][-1] + 1:
            corridas[-1].append(x)
        else:
            corridas.append([x])
    tramo = max(corridas, key=len)
    mt = viva & g1 & np.isin(b + 1, tramo)
    rho = {int(w): float(spearmanr(b[mt & (pozo == w)], ki[mt & (pozo == w)])[0]) for w in np.unique(pozo)}
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'ki67_untreated_g1.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(tramo=tramo, spearman_por_pozo=rho), f, indent=1)


if __name__ == '__main__':
    main()
