# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure S2 | Fine-mapping results  (compact, Arial, vector output)
 v5:
   - Fine-mapping result number -> horizontal BARS (orange, the main story)
   - Cell type number -> LOLLIPOP markers (thin stem + dot, blue) overlaid
     on the same rows: visually secondary, no double-bar clutter
   - light blue band marks the Simulate block
   - log-x, value labels on both, 3.2 in compact height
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
          134, 1383, 344, 58, 22, 15805]

COL_CT = '#0072B2'  # cell type lollipops
COL_FM = '#D55E00'  # fine-mapping bars
SIM_N = 5

# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(5.0, 3.2))
fig.subplots_adjust(left=0.155, right=0.965, top=0.90, bottom=0.145)

n = len(names)
ypos = np.arange(n)[::-1].astype(float)
h = 0.34  # bar thickness

# ---- light band behind the Simulate block ----
ax.axhspan(ypos[SIM_N - 1] - 0.5, ypos[0] + 0.5,
           color='#0072B2', alpha=0.06, zorder=0)

# ---- fine-mapping bars (main) ----
ax.barh(ypos, fm_num, height=h, color=COL_FM, edgecolor='white', lw=0.3,
        label='Fine-mapping result number', zorder=3)

# ---- cell type number as lollipops (thin stem + dot) ----
ax.hlines(ypos + 0.22, 1, ct_num, color=COL_CT, lw=0.9, alpha=0.85,
          zorder=2)
ax.plot(ct_num, ypos + 0.22, 'o', ms=3.6, color=COL_CT,
        markeredgecolor='white', markeredgewidth=0.5,
        label='Cell type number', zorder=4)

# Platform ">150": open marker to signal the value is a lower bound
if ct_gt[-1]:
    ax.plot(ct_num[-1], ypos[-1] + 0.22, 'o', ms=3.6,
            markerfacecolor='white', markeredgecolor=COL_CT,
            markeredgewidth=0.9, zorder=5)

# ---- value labels ----
for yv, v in zip(ypos, fm_num):
    ax.text(v * 1.18, yv, f'{v:,}', ha='left', va='center',
            fontsize=5.8, color=COL_FM)
for yv, v, gt in zip(ypos + 0.22, ct_num, ct_gt):
    lab = f'>{v:,}' if gt else f'{v:,}'
    ax.text(v * 1.35, yv, lab, ha='left', va='center',
            fontsize=5.8, color=COL_CT)

# ---------------- axes cosmetics ----------------
ax.set_xscale('log')
ax.set_xlim(1, 60000)
ax.set_ylim(-0.65, n - 0.35)

ax.set_yticks(ypos)
ax.set_yticklabels(names, fontsize=6.8)
for t in ax.get_yticklabels()[:SIM_N]:
    t.set_color(COL_CT)

ax.set_xlabel('Number (log scale)', fontsize=6.8)
ax.tick_params(axis='x', labelsize=6.2, length=2.5, color='0.6')
ax.tick_params(axis='y', length=0)
ax.xaxis.set_major_formatter(
    mpl.ticker.FuncFormatter(lambda x, p: f'{int(x):,}'))
ax.set_xticks([1, 10, 100, 1000, 10000])
ax.grid(axis='x', color='0.92', lw=0.5, zorder=0)
ax.set_axisbelow(True)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_color('0.6')

# legend: one row above the panel
ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.02, 1.0, 0.1),
          ncol=2, frameon=False, fontsize=6.5,
          handlelength=1.1, handleheight=0.8,
          borderaxespad=0, columnspacing=1.4, alignment='left')

fig.savefig(r'E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\record\data\Figure1S_fine_mapping_bars_v5.pdf', facecolor='white')
