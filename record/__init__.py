# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure 1 | Four-ring donut  (all Arial, vector output)
 Text rules : tangential = follows the circle (never upside-down)
              radial    = first letter toward the CENTRE, reads outward
 Outer ring : tissue/cancer labels placed OUTSIDE the colour strip
 Ring guide : vertical dashed spine at the 12 o'clock gap, one numbered
              annotation per ring (1 Sample ... 4 Tissue types)
 Ring 2     : subtle depth ∝ log10 cell number (dark end capped at 0.72)
 NEW        : Okabe-Ito colour-blind-safe palette -- vivid, harmonised,
              matched medium lightness -> crisp, NOT foggy (v8 was over-
              muted). Colour lum check printed at the end.
==============================================================================
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial'],
                     'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42})

# ---------------- data ----------------
sim_rows = [1981, 2771, 4801, 5591, 5887, 5885, 5873, 5828, 5646, 5891, 5763, 5664, 5852, 5360,
            489, 2965, 5904, 8891, 11714, 14597, 17640, 23387, 29078]
SIM = sum(sim_rows)  # 187,458

FETAL_T = ['Adrenal', 'Cerebellum', 'Cerebrum', 'Eye', 'Heart', 'Intestine', 'Kidney',
           'Liver', 'Lung', 'Muscle', 'Pancreas', 'Placenta', 'Spleen', 'Stomach', 'Thymus']
TCGA_T = ['BRCA', 'SKCM', 'COAD', 'BLCA', 'GBM', 'KIRC', 'LUAD', 'KIRP']

samples = [('Simulate', SIM, '2–6', ['PBMC']),
           ('PBMC', 28774, '26', ['PBMC']),
           ('Fetal organ', 330332, '71', FETAL_T),
           ('TCGA', 177171, '15', TCGA_T),
           ('AD', 22566, '7', ['Brain']),
           ('BBC', 30805, '20', ['Skin'])]
names = [s[0] for s in samples]
cells = np.array([s[1] for s in samples], float)
TOT = cells.sum()

# ---- Okabe-Ito palette (colour-blind safe, journal standard) ----
# vivid enough to separate hues, same medium lightness -> harmonised, crisp
base = {'Simulate': '#999999',  # neutral grey   (computed data)
        'PBMC': '#0072B2',  # blue
        'Fetal organ': '#D55E00',  # vermillion     (largest dataset)
        'TCGA': '#CC79A7',  # reddish purple
        'AD': '#009E73',  # bluish green
        'BBC': '#E69F00'}  # orange
rgb = lambda c: np.array(mpl.colors.to_rgb(c))
shade = lambda c, f: tuple(rgb(c) * f + (1 - f) * np.ones(3))
darken = lambda c, f=0.6: tuple(rgb(c) * f)
lum = lambda c: 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]

HORIZ = {'AD', 'BBC', 'PBMC'}  # radial in rings 1-2

# ---- Ring 2 subtle depth ∝ log10(cell number) ----
cnorm = Normalize(vmin=np.log10(cells.min()), vmax=np.log10(cells.max()))
cell_frac = lambda n: float(cnorm(np.log10(n)))
DEEP, LIGHT = 0.72, 0.55  # gentle ramp within the base hue


def cell_shade(col, frac):
    return tuple(rgb(col) * (LIGHT + (DEEP - LIGHT) * frac))


# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(6.8, 6.6))
fig.subplots_adjust(left=0.03, right=0.97, top=0.95, bottom=0.09)
ax.set(aspect='equal');
ax.axis('off')
ax.set_xlim(-1.60, 1.60);
ax.set_ylim(-1.52, 1.55)

R1, R2, R3, R4 = (0.30, 0.50), (0.55, 0.71), (0.76, 0.87), (0.91, 1.00)
start, gap = 90.0, 1.2  # Simulate starts at 12 o'clock
spans = (360 - gap * len(samples)) * cells / TOT  # angle ∝ cell number


def trot(th):  # tangential, never upside-down
    th %= 360
    return th - 90 if 0 <= th <= 180 else th + 90


def radial_text(ax, r, txt, deg, **kw):
    """Radial text, first letter toward the centre, reads centre -> outward."""
    tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, deg) + ax.transData)
    ax.text(r, 0, txt, rotation=deg, rotation_mode='anchor',
            ha='left', va='center', transform=tr, **kw)


ang = start
for i, (nm, c, ct, tl) in enumerate(samples):
    sp, col = spans[i], base[nm]
    a0, a1 = ang - sp, ang
    m = (a0 + a1) / 2;
    md = np.radians(m)
    small = np.degrees(sp) < 15
    f = cell_frac(c)

    # ---- Ring 1: sample ----
    ax.add_patch(Wedge((0, 0), R1[1], a0, a1, width=R1[1] - R1[0], facecolor=col,
                       edgecolor='white', lw=1.2))
    if nm in HORIZ:  # radial -> centre-out
        radial_text(ax, R1[0] + 0.015, nm, m, fontsize=6.2,
                    fontweight='bold', color='#1A1A1A')
    else:  # tangential
        ax.text(0.40 * np.cos(md), 0.40 * np.sin(md), nm,
                rotation=trot(m), rotation_mode='anchor',
                ha='center', va='center', fontsize=6.8, fontweight='bold',
                color='white' if lum(rgb(col)) < 0.55 else '#1A1A1A')

    # ---- Ring 2: cell number — subtle depth ∝ log10(cells) ----
    r2_col = cell_shade(col, f)
    ax.add_patch(Wedge((0, 0), R2[1], a0, a1, width=R2[1] - R2[0], facecolor=r2_col,
                       edgecolor='white', lw=1.0))
    txt2c = '#FFFFFF' if lum(r2_col) < 0.42 else '#1A1A1A'
    fs2 = 5.4 if small else 6.0
    if nm in HORIZ:
        radial_text(ax, R2[0] + 0.015, f'{int(c):,}', m, fontsize=fs2,
                    color=txt2c)
    else:
        ax.text(0.63 * np.cos(md), 0.63 * np.sin(md), f'{int(c):,}',
                rotation=trot(m), rotation_mode='anchor',
                ha='center', va='center', fontsize=fs2, color=txt2c)

    # ---- Ring 3: cell-type number ----
    ax.add_patch(Wedge((0, 0), R3[1], a0, a1, width=R3[1] - R3[0], facecolor=col,
                       alpha=0.40, edgecolor='white', lw=1.0))
    ax.text(0.815 * np.cos(md), 0.815 * np.sin(md), ct,
            rotation=trot(m) if small else 0, rotation_mode='anchor',
            ha='center', va='center', fontsize=6.3, fontweight='bold',
            color='#1A1A1A')

    # ---- Outer ring: crisp ramp 0.50->0.95 (restored contrast) ----
    n = len(tl);
    sub = np.linspace(a0, a1, n + 1)
    for k, (t, sk) in enumerate(zip(tl, np.linspace(0.50, 0.95, n))):
        s0, s1 = sub[k], sub[k + 1];
        sm = (s0 + s1) / 2
        ax.add_patch(Wedge((0, 0), R4[1], s0, s1, width=R4[1] - R4[0],
                           facecolor=shade(col, sk), edgecolor='white', lw=0.6))
        radial_text(ax, R4[1] + 0.045, t, sm, fontsize=5.6,
                    fontweight='bold', color=darken(col, 0.70))
    ax.add_patch(Wedge((0, 0), R4[1] + 0.028, a0, a1, width=0.018, facecolor=col,
                       edgecolor='white', lw=0.4))
    ang -= (sp + gap)

# ---------------- ring guide at the 12 o'clock gap ----------------
ax.add_line(Line2D([0, 0], [R1[0], R4[1] + 0.035], lw=0.7, color='0.55',
                   ls=(0, (2, 2)), zorder=1))
ring_tags = [(0.40, '1: Sample'),
             (0.63, '2: Cell number'),
             (0.815, '3: Cell-type number'),
             (0.955, '4: Tissue/cancer types')]
for rmid, txt in ring_tags:
    ax.plot([0], [rmid], marker='o', ms=2.4, color='0.35', zorder=3)
    ax.text(0.035, rmid, txt, rotation=0, ha='left', va='center',
            fontsize=5, fontweight='bold', color='#1A1A1A')

# ---------------- centre ----------------
ax.text(0, 0.05, f'{int(TOT):,}', ha='center', va='center',
        fontsize=14, fontweight='bold', color='#1A1A1A')
ax.text(0, -0.11, 'total cells (6 samples)', ha='center', va='center',
        fontsize=6.3, color='0.40')

fig.text(0.5, 0.045, 'Angle ∝ cell number; Ring-2 shading subtly follows '
                     'log10 cell number', ha='center', fontsize=6.3, color='0.35')

fig.savefig('/mnt/data/Figure1_four_rings_v9.png', dpi=450, facecolor='white')
fig.savefig('/mnt/data/Figure1_four_rings_v9.pdf', facecolor='white')
print(f'Simulate={SIM:,}  Total={int(TOT):,}')
for n in names:
    c = rgb(base[n])
    print(f'{n:12s} {base[n]}  relative luminance = {lum(c):.2f}')
