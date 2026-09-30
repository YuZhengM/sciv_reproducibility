# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure 1 | Four-ring donut  (all Arial, vector output)
 v12 (on v11): make ALL numbers/letters fit
   - ring-guide tags now VERTICAL along the dashed spine (were horizontal
     and ran into the rings, colliding with 'Simulate' and '28,774')
   - radial texts (HORIZ samples) now CENTRED inside their band
     (ha='center' at band mid-radius) instead of starting at the inner
     edge -> long numbers like 28,774 / 30,805 can never overflow
   - footnote '∝' via mathtext (Arial Type42 has no propto glyph)
==============================================================================
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial'],
                     'font.size': 8, 'pdf.fonttype': 42, 'ps.fonttype': 42})

# ---------------- data ----------------
sim_rows = [1981, 2771, 4801, 5591, 5887, 5885, 5873, 5828, 5646, 5891, 5763, 5664, 5852, 5360,
            2965, 5904, 8891, 11714, 14597, 17640, 23387, 29078]
SIM = sum(sim_rows)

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

# ---- Okabe-Ito palette ----
base = {'Simulate': '#999999',
        'PBMC': '#0072B2',
        'Fetal organ': '#D55E00',
        'TCGA': '#CC79A7',
        'AD': '#009E73',
        'BBC': '#E69F00'}
rgb = lambda c: np.array(mpl.colors.to_rgb(c))
shade = lambda c, f: tuple(rgb(c) * f + (1 - f) * np.ones(3))
darken = lambda c, f=0.6: tuple(rgb(c) * f)
lum = lambda c: 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]

HORIZ = {'AD', 'BBC', 'PBMC'}

cnorm = Normalize(vmin=np.log10(cells.min()), vmax=np.log10(cells.max()))
cell_frac = lambda n: float(cnorm(np.log10(n)))
DEEP, LIGHT = 0.72, 0.55

def cell_shade(col, frac):
    return tuple(rgb(col) * (LIGHT + (DEEP - LIGHT) * frac))

# ---------------- radii (v11 layout) ----------------
R1 = (0.28, 0.45)
R2 = (0.51, 0.72)
R3 = (0.77, 0.88)
R4 = (0.92, 1.01)

RMID1 = (R1[0] + R1[1]) / 2
RMID2 = (R2[0] + R2[1]) / 2
RMID3 = (R3[0] + R3[1]) / 2
R4_LAB = R4[1] + 0.045

FS_R1_TAN, FS_R1_RAD   = 7.8, 7.0
FS_R2_RAD, FS_R2_TAN   = 6.5, 6.8
FS_R3                  = 7.3
FS_TISSUE              = 6.6
FS_TAG                 = 5.8
FS_CENTRE, FS_CENTRE_S = 15.5, 7.2
FS_FOOT                = 7.0

# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(5.4, 5.2))
fig.subplots_adjust(left=0.03, right=0.97, top=0.95, bottom=0.09)
ax.set(aspect='equal')
ax.axis('off')
ax.set_xlim(-1.78, 1.78)
ax.set_ylim(-1.62, 1.66)

start, gap = 90.0, 1.2
spans = (360 - gap * len(samples)) * cells / TOT


def trot(th):
    th %= 360
    return th - 90 if 0 <= th <= 180 else th + 90


def radial_text(ax, r, txt, deg, centered=True, **kw):
    """Radial text. centered=True -> text CENTRED on radius r (never
    overflows the band on either side); centered=False -> starts at r."""
    tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, deg) + ax.transData)
    ax.text(r, 0, txt, rotation=deg, rotation_mode='anchor',
            ha='center' if centered else 'left', va='center',
            transform=tr, **kw)


ang = start
for i, (nm, c, ct, tl) in enumerate(samples):
    sp, col = spans[i], base[nm]
    a0, a1 = ang - sp, ang
    m = (a0 + a1) / 2
    md = np.radians(m)
    small = np.degrees(sp) < 15
    f = cell_frac(c)

    # ---- Ring 1: sample (radial text CENTRED in band) ----
    ax.add_patch(Wedge((0, 0), R1[1], a0, a1, width=R1[1] - R1[0], facecolor=col,
                       edgecolor='white', lw=1.2))
    if nm in HORIZ:
        radial_text(ax, RMID1, nm, m, fontsize=FS_R1_RAD,
                    fontweight='bold', color='#1A1A1A')
    else:
        ax.text(RMID1 * np.cos(md), RMID1 * np.sin(md), nm,
                rotation=trot(m), rotation_mode='anchor',
                ha='center', va='center', fontsize=FS_R1_TAN, fontweight='bold',
                color='white' if lum(rgb(col)) < 0.55 else '#1A1A1A')

    # ---- Ring 2: cell number (radial text CENTRED in band) ----
    r2_col = cell_shade(col, f)
    ax.add_patch(Wedge((0, 0), R2[1], a0, a1, width=R2[1] - R2[0], facecolor=r2_col,
                       edgecolor='white', lw=1.0))
    txt2c = '#FFFFFF' if lum(r2_col) < 0.42 else '#1A1A1A'
    if nm in HORIZ:
        radial_text(ax, RMID2, f'{int(c):,}', m, fontsize=FS_R2_RAD,
                    color=txt2c)
    else:
        ax.text(RMID2 * np.cos(md), RMID2 * np.sin(md), f'{int(c):,}',
                rotation=trot(m), rotation_mode='anchor',
                ha='center', va='center', fontsize=FS_R2_TAN, color=txt2c)

    # ---- Ring 3: cell-type number ----
    ax.add_patch(Wedge((0, 0), R3[1], a0, a1, width=R3[1] - R3[0], facecolor=col,
                       alpha=0.40, edgecolor='white', lw=1.0))
    ax.text(RMID3 * np.cos(md), RMID3 * np.sin(md), ct,
            rotation=trot(m) if small else 0, rotation_mode='anchor',
            ha='center', va='center', fontsize=FS_R3, fontweight='bold',
            color='#1A1A1A')

    # ---- Outer ring ----
    n = len(tl)
    sub = np.linspace(a0, a1, n + 1)
    for k, (t, sk) in enumerate(zip(tl, np.linspace(0.50, 0.95, n))):
        s0, s1 = sub[k], sub[k + 1]
        sm = (s0 + s1) / 2
        ax.add_patch(Wedge((0, 0), R4[1], s0, s1, width=R4[1] - R4[0],
                           facecolor=shade(col, sk), edgecolor='white', lw=0.6))
        radial_text(ax, R4_LAB, t, sm, centered=False, fontsize=FS_TISSUE,
                    fontweight='bold', color=darken(col, 0.70))
    ax.add_patch(Wedge((0, 0), R4[1] + 0.028, a0, a1, width=0.018, facecolor=col,
                       edgecolor='white', lw=0.4))
    ang -= (sp + gap)

# ---------------- ring guide: VERTICAL tags along the spine ----------------
ax.add_line(Line2D([0, 0], [R1[0], R4[1] + 0.035], lw=0.7, color='0.55',
                   ls=(0, (2, 2)), zorder=1))
ring_tags = [(RMID1, '1: Sample'),
             (RMID2, '2: Cell number'),
             (RMID3, '3: Cell-type number'),
             ((R4[0] + R4[1]) / 2, '4: Tissue/cancer types')]
for rmid, txt in ring_tags:
    ax.plot([0], [rmid], marker='o', ms=2.4, color='0.35', zorder=3)
    # rotated 90 deg -> the tag runs ALONG the spine, only ~1 line wide,
    # so it never extends into the rings on either side
    ax.text(0.035, rmid, txt, ha='left', va='center',
            fontsize=FS_TAG, fontweight='bold', color='#1A1A1A')

# ---------------- centre ----------------
ax.text(0, 0.05, f'{int(TOT):,}', ha='center', va='center',
        fontsize=FS_CENTRE, fontweight='bold', color='#1A1A1A')
ax.text(0, -0.11, 'total cells (6 samples)', ha='center', va='center',
        fontsize=FS_CENTRE_S, color='0.40')

fig.text(0.5, 0.045,
         'Angle $\\propto$ cell number; Ring-2 shading subtly follows log$_{10}$ cell number',
         ha='center', fontsize=FS_FOOT, color='0.35')

fig.savefig(r'E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\record\data\Figure1_four_rings_v12.pdf',
            facecolor='white')
