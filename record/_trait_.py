# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure S2 | Fine-mapping results  (compact, Arial, vector output) -- VERTICAL
 v7 (on v6): layout rotated 90 deg
   - bars now grow UPWARD: bar(x, height = v - BAR_FLOOR, bottom = BAR_FLOOR)
   - cell-type lollipops: vertical stems (vlines) at x - 0.22
   - category names on the X axis (rotated 90 deg)
   - value labels rotated 90 deg above bars/markers
   - Simulate band: axvspan instead of axhspan
   - y axis log scale (was x axis); BAR_FLOOR fix from v6 preserved
     (no log(0): every bar drawn explicitly from 1)
==============================================================================
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial'],
                     'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42})

# ---------------- data (11 rows: 5 simulate + 6 real) ----------------
names = ['Simulate (2)', 'Simulate (3)', 'Simulate (4)', 'Simulate (5)',
         'Simulate (6)',
         'PBMC', 'Fetal organ', 'TCGA', 'AD', 'BBC', 'Platform']
ct_num = [2, 3, 4, 5, 6,
          26, 71, 15, 7, 20, 150]
ct_gt = [False] * 5 + [False, False, False, False, False, True]  # Platform >150
fm_num = [65, 119, 124, 157, 423,
          134, 1383, 344, 58, 22, 15884]

COL_CT = '#0072B2'  # cell type lollipops
COL_FM = '#D55E00'  # fine-mapping bars
SIM_N  = 5

# bars START at the axis floor (log axis: never from 0)
YMIN      = 1.0        # axis floor
BAR_FLOOR = 1.0        # bars START here

# ---------------- figure (portrait) ----------------
fig, ax = plt.subplots(figsize=(3, 3))
# fig.subplots_adjust(left=0.145, right=0.965, top=0.935, bottom=0.175)

n     = len(names)
xpos  = np.arange(n, dtype=float)
w     = 0.34  # bar thickness

# ---- light band behind the Simulate block ----
ax.axvspan(xpos[0] - 0.5, xpos[SIM_N - 1] + 0.5,
           color='#0072B2', alpha=0.06, zorder=0)

# ---- fine-mapping bars: EXPLICITLY from BAR_FLOOR up to v ----
fm_arr = np.asarray(fm_num, float)
ax.bar(xpos, fm_arr - BAR_FLOOR, bottom=BAR_FLOOR,
       width=w, color=COL_FM, edgecolor='white', lw=0.3,
       label='Fine-mapping result number', zorder=3)

# ---- cell type number as lollipops (stems start at 1, offset left) ----
ax.vlines(xpos - 0.22, YMIN, ct_num, color=COL_CT, lw=0.9, alpha=0.85,
          zorder=2)
ax.plot(xpos - 0.22, ct_num, 'o', ms=3.6, color=COL_CT,
        markeredgecolor='white', markeredgewidth=0.5,
        label='Cell type number', zorder=4)

# Platform ">150": open marker to signal the value is a lower bound
if ct_gt[-1]:
    ax.plot(xpos[-1] - 0.22, ct_num[-1], 'o', ms=3.6,
            markerfacecolor='white', markeredgecolor=COL_CT,
            markeredgewidth=0.9, zorder=5)

# ---- value labels (rotated 90, above bar tops / markers) ----
for xv, v in zip(xpos, fm_num):
    ax.text(xv + 0.06, v * 1.18, f'{v:,}', rotation=90,
            ha='center', va='bottom', fontsize=5.6, color=COL_FM)
for xv, v, gt in zip(xpos - 0.22, ct_num, ct_gt):
    lab = f'>{v:,}' if gt else f'{v:,}'
    ax.text(xv, v * 1.35, lab, rotation=90,
            ha='center', va='bottom', fontsize=5.6, color=COL_CT)

# ---------------- axes cosmetics ----------------
ax.set_yscale('log')
ax.set_ylim(YMIN, 150000)          # headroom for the rotated labels
ax.set_xlim(-0.65, n - 0.35)

ax.set_xticks(xpos)
ax.set_xticklabels(names, rotation=90, fontsize=6.8)
for t in ax.get_xticklabels()[:SIM_N]:
    t.set_color(COL_CT)

ax.set_ylabel('Number (log scale)', fontsize=6.8)
ax.tick_params(axis='y', labelsize=6.2, length=2.5, color='0.6')
ax.tick_params(axis='x', length=0)
ax.yaxis.set_major_formatter(
    mpl.ticker.FuncFormatter(lambda y, p: f'{int(y):,}'))
ax.set_yticks([1, 10, 100, 1000, 10000])
ax.grid(axis='y', color='0.92', lw=0.5, zorder=0)
ax.set_axisbelow(True)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.spines['left'].set_color('0.6')
ax.spines['bottom'].set_visible(False)

# legend: one row above the panel
ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.00, 1.0, 0.1),
          ncol=2, frameon=False, fontsize=6.2,
          handlelength=1.1, handleheight=0.8,
          borderaxespad=0, columnspacing=1.2, alignment='left')

fig.savefig(r'E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\record\data\Figure1S_fine_mapping_bars_v7.pdf',
            facecolor='white', bbox_inches='tight', pad_inches=0.1)
