import os
import io
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats
from PIL import Image

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D_REC = os.path.join(RAIZ, 'results', 'synthetic_recovery')
D_TWO = os.path.join(RAIZ, 'results', 'synthetic_two_groups')
SALIDA = os.path.join(RAIZ, 'outputs', 'figures', 'S7_Fig')
R_REC = json.load(open(os.path.join(D_REC, 'results.json'), encoding='utf-8'))
V = {v['nombre']: v for v in R_REC['verdades']}
R_TWO = {g: json.load(open(os.path.join(D_TWO, 'results_%s.json' % g), encoding='utf-8')) for g in ('control', 'palbo', 'noco')}
PAL_N = ['fitted', 'palbociclib more sensitive', 'palbociclib less sensitive', 'palbociclib narrower', 'palbociclib wider']
NOC_N = ['fitted', 'retention shorter', 'retention longer', 'retention narrower', 'retention wider']
PAL_T = [('Estimated', 'mean 0.11, SD 0.30'), ('More sensitive', 'mean −0.2'), ('Less sensitive', 'mean 0.45'), ('Narrower', 'SD 0.10'),
         ('Wider', 'SD 0.60'), ('Two groups', '70% at −0.2, 30% at 0.45')]
NOC_T = [('Estimated', 'mean 19.1 h, SD 2.4 h'), ('Shorter', 'mean 17.6 h'), ('Longer', 'mean 20.6 h'), ('Narrower', 'SD 1.2 h'),
         ('Wider', 'SD 4.8 h'), ('Two groups', '15.5 h and 21.5 h')]
PAL_E = [a for a, b in PAL_T]
NOC_E = [a for a, b in NOC_T]
PAL, NOC, GR, BAR = '#95577F', '#2F7F7A', '#8A8A8A', '#B4B4B4'
FATE = ['#95577F', '#D3B3C8', '#9A9A9A']

DPI = 300
W_IN = 7.5
FS, FS_TIT, FS_VAL, FS_TX, FS_G, FS_KEY, FS_LET = 8, 7.5, 6.6, 7, 7, 7.5, 10
PAD_TIT = 11
IZQ, DER, SEP = 0.55, 0.10, 0.14
PW = (W_IN - IZQ - DER - 5 * SEP) / 6
ALTO, ALTO_E, ENTRE_EFG = 0.74, 1.40, 0.62
TOPE, TIT, LAB, AIRE, LET_E = 0.03, 0.26, 0.37, 0.08, 0.13
BAJO_FILA = 0.245
HUECO_PX, MARGEN_PX = 81, 25
yA = TOPE + TIT
yB = yA + ALTO + LAB + AIRE
yC = yB + ALTO + LAB + AIRE + TIT
yD = yC + ALTO + LAB + AIRE
yE = yD + ALTO + LAB + AIRE + LET_E


def dz(z, comps):
    return sum(w * stats.norm(mu, sd).pdf(z) for w, mu, sd in comps)


def dh(t, comps):
    return sum(w * stats.gamma(a=k, scale=m / k).pdf(t) for w, k, m in comps)


def construir(H, y_clave):
    plt.rcParams.update({'font.size': FS, 'font.family': 'Arial', 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig = plt.figure(figsize=(W_IN, H))

    def caja(x, y_top, w, h):
        return fig.add_axes([x / W_IN, (H - y_top - h) / H, w / W_IN, h / H])

    def fila(y_top):
        return [caja(IZQ + i * (PW + SEP), y_top, PW, ALTO) for i in range(6)]

    aA, aB, aC, aD = fila(yA), fila(yB), fila(yC), fila(yD)
    anchos = np.array([2.1, 1.35, 1.0])
    util = W_IN - IZQ - DER - 2 * ENTRE_EFG
    wE = util * anchos / anchos.sum()
    aE = caja(IZQ, yE, wE[0], ALTO_E)
    aF = caja(IZQ + wE[0] + ENTRE_EFG, yE, wE[1], ALTO_E)
    aG = caja(IZQ + wE[0] + wE[1] + 2 * ENTRE_EFG, yE, wE[2], ALTO_E)
    rng = np.random.default_rng(1)

    def jit(n):
        return (rng.random(n) - 0.5) * 0.36

    dat_p = [V[k]['datos_juego_0']['ICp'] for k in PAL_N] + [R_TWO['palbo']['datos_juego_0']['ICp']]
    dat_n = [V[k]['datos_juego_0']['ICn'] for k in NOC_N] + [R_TWO['noco']['datos_juego_0']['ICn']]
    for fila_, datos, titulos in ((aA, dat_p, PAL_T), (aC, dat_n, NOC_T)):
        tops = []
        for a, C, (t1, t2) in zip(fila_, datos, titulos):
            P = np.array(C, float)
            P = P / P.sum(1, keepdims=True)
            m, s = P.mean(0), P.std(0, ddof=1)
            b = np.arange(1, 31)
            a.bar(b, m, width=1.0, color=BAR, lw=0, zorder=2)
            a.vlines(b, np.maximum(m - 2 * s, 0), m + 2 * s, color='#404040', lw=0.5, zorder=3)
            tops.append((m + 2 * s).max())
            a.set_title(t1, fontsize=FS_TIT, pad=PAD_TIT)
            a.text(0.5, 1.02, t2, transform=a.transAxes, ha='center', va='bottom', fontsize=FS_VAL, color='#333333')
        yl = 1.08 * max(tops)
        for i, a in enumerate(fila_):
            a.set_xlim(0.5, 30.5)
            a.set_ylim(0, yl)
            a.set_xticks([1, 15, 30])
            a.tick_params(axis='x', labelsize=FS_TX)
            if i == 0:
                a.set_ylabel('Share of cells')
                a.set_yticks([0, 0.2, 0.4] if yl > 0.45 else [0, 0.2])
            else:
                a.set_yticks([])
                a.spines['left'].set_visible(False)
    z = np.linspace(-1.0, 1.3, 700)
    casos_p = [([(1.0,) + tuple(V[n]['palbo'])], [[(1.0, r['mu'], r['sd'])] for r in V[n]['replicas']]) for n in PAL_N]
    casos_p.append((R_TWO['palbo']['palbo'], [r['palbo2']['comps'] for r in R_TWO['palbo']['replicas']]))
    t = np.linspace(8, 32, 600)
    casos_n = [([(1.0,) + tuple(V[n]['hold'])], [[(1.0, r['hold'][0], r['hold'][1])] for r in V[n]['replicas']]) for n in NOC_N]
    casos_n.append((R_TWO['noco']['hold'], [r['noco2']['comps'] for r in R_TWO['noco']['replicas']]))
    for fila_, casos, x, dens, col in ((aB, casos_p, z, dz, PAL), (aD, casos_n, t, dh, NOC)):
        for k, (a, (verd, recs)) in enumerate(zip(fila_, casos)):
            yv = dens(x, verd)
            techo = (2.2 if k == 5 else 1.6) * yv.max()
            for c in recs:
                a.plot(x, dens(x, c), color=col, lw=0.5, alpha=0.55, zorder=2)
            a.plot(x, yv, color='k', lw=1.3, zorder=3)
            a.set_ylim(0, techo)
    for fila_, xt in ((aB, [-1, 0, 1]), (aD, [10, 20, 30])):
        for i, a in enumerate(fila_):
            a.set_xticks(xt)
            a.tick_params(axis='x', labelsize=FS_TX)
            a.set_yticks([])
            a.spines['left'].set_visible(i == 0)
        fila_[0].set_ylabel('Density')
    for fila_, txt in ((aA, 'Bin of cell-cycle time'), (aB, 'Palbociclib sensitivity z'), (aC, 'Bin of cell-cycle time'),
                       (aD, 'Mitotic retention time (h)')):
        p0, p1 = fila_[0].get_position(), fila_[-1].get_position()
        fig.text(0.5 * (p0.x0 + p1.x1), p0.y0 - BAJO_FILA / H, txt, ha='center', va='top', fontsize=FS)
    fates = [(V[n]['destinos'], [r['destinos'] for r in V[n]['replicas']]) for n in PAL_N]
    fates.append((R_TWO['palbo']['destinos'], [r['palbo2']['destinos'] for r in R_TWO['palbo']['replicas']]))
    for i, (verd, recs) in enumerate(fates):
        recs = np.array(recs)
        for c in range(3):
            xc = i + (c - 1) * 0.24
            lo, me, hi = np.percentile(recs[:, c], [5, 50, 95])
            aE.plot([xc, xc], [lo, hi], color=FATE[c], lw=1.2, zorder=3)
            aE.scatter([xc], [me], s=9, color=FATE[c], zorder=4, lw=0)
            aE.plot([xc - 0.09, xc + 0.09], [verd[c]] * 2, color='k', lw=1.0, zorder=5)
    aE.set_ylabel('Palbociclib fate at 24 h (%)')
    aE.set_ylim(0, 70)
    aE.set_yticks(range(0, 71, 10))
    aE.set_xticks(range(6))
    aE.set_xticklabels(PAL_E, fontsize=FS_TX, rotation=35, ha='right', rotation_mode='anchor')
    aE.set_xlim(-0.6, 5.6)
    mits = [(V[n]['mitosis24'], [r['mitosis24'] for r in V[n]['replicas']]) for n in NOC_N]
    mits.append((R_TWO['noco']['mitosis24'], [r['noco2']['mitosis24'] for r in R_TWO['noco']['replicas']]))
    for i, (verd, recs) in enumerate(mits):
        aF.scatter(i + jit(len(recs)), recs, s=5, color=NOC, alpha=0.6, lw=0, zorder=3)
        aF.plot([i - 0.28, i + 0.28], [verd, verd], color='k', lw=1.2, zorder=4)
    aF.set_ylabel('Cells in mitosis at 24 h (%)')
    aF.set_xticks(range(6))
    aF.set_xticklabels(NOC_E, fontsize=FS_TX, rotation=35, ha='right', rotation_mode='anchor')
    aF.set_xlim(-0.6, 5.6)
    for g, clave, col, x in (('control', 'palbo2', GR, 0), ('palbo', 'palbo2', PAL, 1), ('control', 'noco2', GR, 2.4), ('noco', 'noco2', NOC, 3.4)):
        y = [r[clave]['dJ'] for r in R_TWO[g]['replicas']]
        aG.scatter(x + jit(len(y)), y, s=5, color=col, alpha=0.7, lw=0, zorder=3)
    aG.axhline(7.81, color='k', lw=0.8, ls='--', zorder=2)
    aG.set_xticks([0, 1, 2.4, 3.4])
    aG.set_xticklabels(['One group', 'Two groups', 'One group', 'Two groups'], fontsize=FS_TX, rotation=35, ha='right', rotation_mode='anchor')
    aG.set_xlim(-0.6, 4.0)
    aG.set_ylim(0, None)
    aG.set_ylabel('Decrease in J with\ntwo components')
    yt = aG.get_ylim()[1]
    aG.text(0.5, yt, 'Palbociclib', ha='center', va='bottom', fontsize=FS_G)
    aG.text(2.9, yt, 'Nocodazole', ha='center', va='bottom', fontsize=FS_G)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()

    def arriba(t_):
        return t_.get_window_extent(ren).y1 / fig.bbox.height

    xl = 0.012
    for l, y in (('A', arriba(aA[0].title)), ('B', aB[0].get_position().y1), ('C', arriba(aC[0].title)), ('D', aD[0].get_position().y1)):
        fig.text(xl, y, l, fontsize=FS_LET, fontweight='bold', va='top', ha='left')
    y_efg = max(arriba(t_) for t_ in aG.texts)
    for a, l in ((aE, 'E'), (aF, 'F'), (aG, 'G')):
        fig.text((xl if a is aE else a.get_position().x0 - 0.50 / W_IN), y_efg, l, fontsize=FS_LET, fontweight='bold', va='top', ha='left')
    key = [Patch(facecolor=BAR, edgecolor='none', label='Synthetic 24 h data, one data set (mean $\\pm$ 2 SD of three replicates)'),
           Line2D([], [], color='k', lw=1.3, label='True distribution'),
           Line2D([], [], color=PAL, lw=0.8, label='Inferred, palbociclib (20 data sets)'),
           Line2D([], [], color=NOC, lw=0.8, label='Inferred, nocodazole (20 data sets)'),
           Line2D([], [], color=FATE[0], lw=1.2, marker='o', ms=3, label='Stopped without dividing (median, 5th$-$95th)'),
           Line2D([], [], color=FATE[1], lw=1.2, marker='o', ms=3, label='Divided, daughters stopped'),
           Line2D([], [], color=FATE[2], lw=1.2, marker='o', ms=3, label='Still cycling'),
           Line2D([], [], color='k', lw=0.8, ls='--', label='Detection threshold (7.81)')]
    fig.legend(handles=key, loc='upper center', ncol=2, frameon=False, fontsize=FS_KEY, bbox_to_anchor=(0.5, 1 - y_clave / H), columnspacing=1.6,
               handlelength=2.0)
    return fig


def png_de(fig):
    buf = io.BytesIO()
    fig.canvas.print_figure(buf, format='png', dpi=DPI)
    return buf.getvalue()


def medir(png, y_clave):
    lleno = (np.asarray(Image.open(io.BytesIO(png)).convert('L')) < 235).any(axis=1)
    r = int(round(y_clave * DPI))
    while not lleno[r]:
        r += 1
    a = r
    while not lleno[a - 1]:
        a -= 1
    return r - a, int(np.where(lleno)[0][-1])


y_guess = yE + ALTO_E + 0.50 + HUECO_PX / DPI
fig = construir(8.75, y_guess)
hueco, ultima = medir(png_de(fig), y_guess)
plt.close(fig)
d = HUECO_PX - hueco
fig = construir((ultima + d + 1 + MARGEN_PX) / DPI, y_guess + d / DPI)
os.makedirs(os.path.dirname(SALIDA), exist_ok=True)
for ext in ('png', 'pdf'):
    fig.savefig(SALIDA + '.' + ext, dpi=DPI)
plt.close(fig)
