# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure S1 | Simulate-only donut  (22 sub-datasets, Arial, vector output)
 v25 (on v24):
   - attribute numbers now RIGHT-ANCHORED: every number ENDS just inside
     the thin group arcs (RARC - 0.008), so short ("2") and long ("5000")
     labels all sit flush against the outer arcs -- no overlap, no gap
   - everything else unchanged from v24
   layout (outside -> inside):
     group arcs 0.710 | attribute numbers ending at 0.702 (right-aligned)
     | data ring 0.45-0.60 (cell numbers, centred) | inner ring 0.30-0.42
     (group names, centred) | centre total
==============================================================================
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Patch
from matplotlib.colors import LinearSegmentedColormap

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial'],
                     'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42})

# ---------------- 22 Simulate sub-datasets ----------------
rows = [('0', 1981, 0, '2'), ('0', 2771, 0, '3'), ('0', 4801, 0, '4'), ('0', 5591, 0, '5'),
        ('0', 5887, 0, '6'),
        ('0.1', 5885, 1, '6'), ('0.2', 5873, 1, '6'), ('0.3', 5828, 1, '6'),
        ('0.4', 5646, 1, '6'), ('0.5', 5891, 1, '6'), ('0.6', 5763, 1, '6'),
        ('0.7', 5664, 1, '6'), ('0.8', 5852, 1, '6'), ('0.9', 5360, 1, '6'),
        ('500', 2965, 2, '6'), ('1000', 5904, 2, '6'),
        ('1500', 8891, 2, '6'), ('2000', 11714, 2, '6'), ('2500', 14597, 2, '6'),
        ('3000', 17640, 2, '6'), ('4000', 23387, 2, '6'), ('5000', 29078, 2, '6')]
cells = np.array([r[1] for r in rows], float)
TOT = cells.sum()

gcol = {0: '#0072B2', 1: '#009E73', 2: '#D55E00'}
glab = {0: 'Cell type number (noise=0)',
        1: 'Noise 0.1–0.9',
        2: 'Depth 500–5000 number/cell'}
gkey = {0: '2 → 6 types', 1: 'noise 0.1 → 0.9', 2: '500 → 5000/cell'}

# group names curved along the inner ring (single line each)
gname = {0: 'Cell type count',
         1: 'Noise 0.1–0.9',
         2: 'Depth 500–5000 number/cell'}

rgb = lambda c: np.array(mpl.colors.to_rgb(c))
shade = lambda c, f: tuple(rgb(c) * f + (1 - f) * np.ones(3))
lum = lambda c: 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]
gmap = {g: LinearSegmentedColormap.from_list(
    f'g{g}', [shade(c, 0.55), shade(c, 0.95)]) for g, c in gcol.items()}


def radial_text_inward(ax, r_end, txt, deg, **kw):
    """text ENDS at r_end and extends INWARD (ha='center'), so every label
    is flush against the outer arcs regardless of its length"""
    tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, deg) + ax.transData)
    ax.text(r_end, 0, txt, rotation=deg, rotation_mode='anchor',
            ha='center', va='center', transform=tr, **kw)


def radial_text_centred(ax, r, txt, deg, **kw):
    """text CENTRED on radius r, rotated tangentially (cell numbers)"""
    tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, deg) + ax.transData)
    ax.text(r, 0, txt, rotation=deg, rotation_mode='anchor',
            ha='center', va='center', transform=tr, **kw)


def curved_text(ax, r, lines, ang_center, fontsize, color,
                lsp=0.021, spacing=1.0):
    """write `lines` ALONG an arc centred at ang_center (deg).
    Direction follows the ring's CLOCKWISE sector order, so text reads
    left-to-right. Upright on the top half, flipped on the bottom half.
    spacing > 1.0 -> wider letter gaps; spacing < 1.0 -> tighter."""
    fig = ax.figure
    p0 = ax.transData.transform((0, 0))
    p1 = ax.transData.transform((1, 0))
    unit = abs(p1[0] - p0[0]) * 72.0 / fig.dpi  # 1 data-unit in points
    top = 0 <= (ang_center % 360.0) <= 180.0
    for li, line in enumerate(lines):
        rl = r - li * lsp  # next line further in
        r_pts = rl * unit
        n = len(line)
        char_w = 0.56 * fontsize * spacing
        tot_a = np.degrees(n * char_w / r_pts)
        if top:
            angs = np.linspace(ang_center + tot_a / 2,
                               ang_center - tot_a / 2, n)
            rotd = lambda a: a - 90.0
        else:
            angs = np.linspace(ang_center - tot_a / 2,
                               ang_center + tot_a / 2, n)
            rotd = lambda a: a + 90.0
        for a, ch in zip(angs, line):
            if ch == ' ':
                continue
            tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, a)
                  + ax.transData)
            ax.text(rl, 0, ch, rotation=rotd(a), rotation_mode='anchor',
                    ha='center', va='center', transform=tr,
                    fontsize=fontsize, fontweight='bold', color=color)


# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(7.2, 7.0))
fig.subplots_adjust(left=0.03, right=0.97, top=0.97, bottom=0.19)
ax.set(aspect='equal')
ax.axis('off')
ax.set_xlim(-1.62, 1.62)
ax.set_ylim(-1.62, 1.57)

R1 = (0.45, 0.60)  # data ring
R2 = (0.30, 0.42)  # inner ring — abuts the data ring
start, gap = 90.0, 0.55
spans = (360 - gap * len(rows)) * cells / TOT

R1M = (R1[0] + R1[1]) / 2.0  # mid radius of the data band
RARC = R1[1] + 0.150  # thin group arcs (0.710)
RNUMEND = RARC - 0.07  # numbers END here (0.702), flush
RTXT2 = (R2[0] + R2[1]) / 2.0  # curved names EXACTLY mid-ring

# shade ramp within each group
grp_rows = {}
for r in rows: grp_rows.setdefault(r[2], []).append(r)
sk_of = {}
for g, rs in grp_rows.items():
    for k, r in enumerate(rs):
        sk_of[id(r)] = np.linspace(0.55, 0.95, len(rs))[k]

# group angular ranges
grp_rng = {}
ang = start
for i, r in enumerate(rows):
    a0, a1 = ang - spans[i], ang
    lo, hi = grp_rng.get(r[2], (a1, a0))
    grp_rng[r[2]] = (min(lo, a0), max(hi, a1))
    ang -= (spans[i] + gap)

# ---------------- draw data ring (22 sectors) ----------------
ang = start
for i, (lab, c, g, ntype) in enumerate(rows):
    sp = spans[i]
    col0 = gcol[g]
    sk = sk_of[id(rows[i])]
    col = shade(col0, sk)
    a0, a1 = ang - sp, ang
    m = (a0 + a1) / 2

    # ---- data ring ----
    ax.add_patch(Wedge((0, 0), R1[1], a0, a1, width=R1[1] - R1[0], facecolor=col,
                       edgecolor='white', lw=0.9))

    # ---- cell number: RADIALLY CENTRED in the coloured band ----
    txtc = 'white' if lum(col) < 0.45 else '#1A1A1A'
    radial_text_centred(ax, R1M, f'{int(c):,}', m,
                        fontsize=4.5, fontweight='bold', color=txtc)

    # ---- attribute number: right-anchored, flush against the thin arcs ----
    head = ntype if g == 0 else lab
    radial_text_inward(ax, RNUMEND, head, m, fontsize=5.6,
                       fontweight='bold', color=tuple(rgb(col0) * 0.70))
    ang -= (sp + gap)

# ---- thin bracket arcs: just outside the attribute numbers ----
for g, (lo, hi) in grp_rng.items():
    th = np.linspace(np.radians(lo), np.radians(hi), 60)
    ax.plot(RARC * np.cos(th), RARC * np.sin(th), lw=1.2, color=gcol[g],
            solid_capstyle='round')

# ---- inner ring: 3 continuous group arcs, NO seams, abutting data ring ----
for g, (lo, hi) in grp_rng.items():
    gm = (lo + hi) / 2.0
    a0 = lo + 0.4
    a1 = hi - 0.4
    ax.add_patch(Wedge((0, 0), R2[1], a0, a1, width=R2[1] - R2[0],
                       facecolor=shade(gcol[g], 0.90),
                       edgecolor='none'))
    curved_text(ax, RTXT2, [gname[g]], gm,
                fontsize=5.0, color=tuple(rgb(gcol[g]) * 0.55),
                spacing=1.15)

# ---------------- centre ----------------
ax.text(0, 0.06, f'{int(TOT):,}', ha='center', va='center',
        fontsize=13.5, fontweight='bold', color='#1A1A1A')
ax.text(0, -0.10, 'Simulate cells\n(22 datasets)', ha='center', va='center',
        fontsize=6.2, color='0.40', linespacing=1.3)

# ============ legend: group hue + within-group shade keys ============
handles = [Patch(facecolor=gcol[g], edgecolor='none', label=glab[g])
           for g in (0, 1, 2)]
fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False,
           fontsize=6.5, handlelength=1.2, handleheight=1.0,
           columnspacing=1.6, bbox_to_anchor=(0.5, 0.105))
key_y = 0.062
for k, g in enumerate((0, 1, 2)):
    x0 = 0.16 + k * 0.27
    gax = fig.add_axes([x0, key_y, 0.10, 0.016])
    gax.imshow(np.linspace(0, 1, 256)[None, :], aspect='auto',
               cmap=gmap[g])
    gax.set_xticks([])
    gax.set_yticks([])
    for s in gax.spines.values(): s.set_visible(False)
    fig.text(x0 - 0.012, key_y + 0.008, gkey[g], ha='right', va='center',
             fontsize=5.6, color=tuple(rgb(gcol[g]) * 0.70), fontweight='bold')
fig.text(0.16, key_y - 0.024,
         'Ring shade: light = first dataset of the sweep, dark = last',
         ha='left', va='center', fontsize=5.6, color='0.40')

fig.text(0.5, 0.155, 'Angle ∝ cell number', ha='center', fontsize=6.2, color='0.35')

fig.savefig(r'E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\record\data\Figure1S_simulate_rings_v25.pdf', facecolor='white')
