import os
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import measured_data as D

OUT = os.path.join(os.path.dirname(HERE), 'results', 'sub2n')
POZOS = (1, 2, 3)


def main():
    b = D.base()
    XD, TP, WELL, I, U = b['XD'], b['TP'], b['WELL'], b['I'], b['U']
    k = 'sin tratar 24 h'
    d2, d4 = U['DNA'][k]['d2'], U['DNA'][k]['d4']
    comp, n = [], []
    for w in POZOS:
        X = XD[(TP == 24) & (WELL == w)]
        M = X[:, I['pHH3']] > U['pHH3']['24']
        rb = X[:, I['pRB']] > U['pRB']['umbral']
        c4 = X[:, I['DNA']] >= U['DNA'][k]['valle']
        sub = ~M & ((X[:, I['DNA']] - d2) / (d4 - d2) < -0.5)
        clase = np.select([M, ~rb, ~c4], [3, 0, 1], 2)
        comp.append(np.bincount(clase[~sub], minlength=4) / (~sub).sum())
        n.append(int(X.shape[0]))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'sub2n_composition.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(datos={k: dict(media=np.mean(comp, 0).tolist(), celdas_por_pozo=n)}), f, indent=1)


if __name__ == '__main__':
    main()
