import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CH = os.path.join(ROOT, 'results', 'numerical_checks')
OUT = os.path.join(ROOT, 'outputs', 'figures')
NOMBRE = 'S4_Fig'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
TINTA, NAR, AZUL, GRIS = '#262626', '#c2410c', '#2563eb', '#8c8c8c'
L = lambda b: json.load(open(os.path.join(CH, '%s.json' % b), encoding='utf-8'))


def main():
    fig = plt.figure(figsize=(183 / 25.4, 78 / 25.4))
    W, H, Y = 0.175, 0.60, 0.30
    X = [0.065, 0.315, 0.555, 0.795]
    ax = [fig.add_axes([x, Y, W, H]) for x in X]
    c = L('multistart')
    A = c['arranques']
    J0 = np.array([a['J0'] for a in A])
    J1 = np.array([a['J'] for a in A])
    conv = J1 < J1.min() + 0.01
    a = ax[0]
    for j0, j1, ok in zip(J0, J1, conv):
        a.plot([0, 1], [j0, j1], '-', color=TINTA if ok else NAR, lw=0.5, alpha=0.45 if ok else 0.9, zorder=2 if ok else 3)
    a.plot(np.zeros(J0.size), J0, 'o', ms=2.4, mfc='white', mec=GRIS, mew=0.6, zorder=4)
    a.plot(np.ones(int(conv.sum())), J1[conv], 'o', ms=3.2, color=TINTA, zorder=5)
    a.plot(np.ones(int((~conv).sum())), J1[~conv], 'o', ms=3.2, color=NAR, zorder=5)
    a.set_yscale('log')
    a.set_xlim(-0.25, 1.25)
    a.set_xticks([0, 1])
    a.set_xticklabels(['Start', 'End'])
    a.set_ylabel('$J$ (24 h)')
    a.text(1.08, J1[conv][0], '%d' % conv.sum(), color=TINTA, va='center', ha='left', fontsize=6.5)
    for j in np.unique(np.round(J1[~conv], 2)):   # runs that end at the same J share one label with their count
        a.text(1.08, j, '%d' % (np.abs(J1[~conv] - j) < 0.01).sum(), color=NAR, va='center', ha='left', fontsize=6.5)
    cols = [('virtual_cells', 'Virtual cells', 250, (-6, 14), [32, 64, 128, 256, 512, 1024]),
            ('sensitivity_nodes', 'Sensitivity nodes (palbociclib)', 202, (-4, 34), [32, 64, 128, 256, 512, 1024]),
            ('speed_nodes', 'Speed nodes', 16, (-3, 14), [1, 2, 4, 8, 16, 32, 64])]
    for k, (clave, xl, modelo, yl, marcas) in enumerate(cols):
        a = ax[k + 1]
        P = L(clave)['puntos']
        ref = max(P, key=lambda f: (f['n'], -(f.get('offset') or 0)))
        ref_r = max([f for f in P if f.get('refit')], key=lambda f: f['n'])
        a.axhline(0, color=GRIS, lw=0.5, ls=':', zorder=1)
        a.axvline(modelo, color=AZUL, lw=0.7, ls='--', zorder=1)

        def dibujar(xs, ys, **kw):
            ys = np.asarray(ys, float)
            dentro = ys <= yl[1]
            a.plot(np.asarray(xs)[dentro], ys[dentro], ls='', zorder=3, **kw)
            for x_, y_ in zip(np.asarray(xs)[~dentro], ys[~dentro]):
                a.plot([x_], [yl[1]], ls='', zorder=3, clip_on=False, **kw)
                a.annotate('%.0f' % y_, (x_, yl[1]), xytext=(0, 3), textcoords='offset points', ha='center', fontsize=5.5, color=kw.get('mec', kw.get('color')))
        dibujar([f['n'] for f in P], [f['J_fijo'] - ref['J_fijo'] for f in P], marker='o', ms=2.6, color=TINTA, alpha=0.75)
        R = [f for f in P if f.get('refit')]
        dibujar([f['n'] for f in R], [f['refit']['J'] - ref_r['refit']['J'] for f in R], marker='s', ms=3.0, mfc='white', mec=NAR, mew=0.8, color=NAR)
        a.set_xscale('log', base=2)
        a.set_xticks(marcas)
        a.set_xticklabels([str(m) for m in marcas])
        a.minorticks_off()
        a.set_ylim(*yl)
        a.set_xlabel(xl)
        a.set_ylabel('$J$ $-$ $J$ at the finest setting')
    for a, l in zip(ax, 'ABCD'):
        p = a.get_position()
        fig.text(p.x0 - 0.055, p.y1 + 0.04, l, fontsize=9, fontweight='bold', va='bottom', ha='left')
    key = [Line2D([], [], marker='o', ls='', ms=3, mfc='white', mec=GRIS, label='A: start of a refinement'),
           Line2D([], [], marker='o', ls='-', lw=0.6, ms=3, color=TINTA, label='A: end, same minimum'),
           Line2D([], [], marker='o', ls='-', lw=0.6, ms=3, color=NAR, label='A: end at a parameter bound'),
           Line2D([], [], marker='o', ls='', ms=3, color=TINTA, alpha=0.75, label='B-D: estimates fixed'),
           Line2D([], [], marker='s', ls='', ms=3, mfc='white', mec=NAR, mew=0.8, label='B-D: refitted'),
           Line2D([], [], color=AZUL, lw=0.7, ls='--', label="B-D: the model's setting")]
    fig.legend(handles=key, loc='lower center', ncol=3, frameon=False, fontsize=6.3, handlelength=2.0, columnspacing=2.0, bbox_to_anchor=(0.5, 0.0))
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, NOMBRE + '.png'), dpi=600)
    fig.savefig(os.path.join(OUT, NOMBRE + '.pdf'))


if __name__ == '__main__':
    main()
