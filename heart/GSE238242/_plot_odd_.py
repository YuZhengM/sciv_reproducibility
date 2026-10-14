import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2_contingency

# ========= 1. 数据 =========
table = np.array([[1610, 3136],
                  [1390, 5850]])
row_labels = ['AF', 'SR']
col_labels = ['Enriched', 'Depleted']

# ========= 2. 统计检验 =========
chi2, p, dof, _ = chi2_contingency(table, correction=False)
a, b, c, d = table.ravel()
OR = a * d / (b * c)
SE = np.sqrt(1/a + 1/b + 1/c + 1/d)
ci_low, ci_high = np.exp(np.log(OR) - 1.96*SE), np.exp(np.log(OR) + 1.96*SE)

def fmt_p(p):
    if p < 1e-300:
        return "P < 1.0 × 10$^{-300}$"
    exp = int(np.floor(np.log10(p)))
    mant = p / 10**exp
    return rf"P = {mant:.1f} × 10$^{{{exp}}}$"

# ========= 3. mosaic 布局 =========
row_fracs = table.sum(axis=1) / table.sum()
col_fracs = table / table.sum(axis=1, keepdims=True)

fig, ax = plt.subplots(figsize=(4.5, 4.5))

COLOR_ENRICHED = '#4878B0'
COLOR_DEPLETED = '#F2F2F2'
EDGE = 'black'
GAP = 0.015

y_top = 1.0
for i, (rl, rf) in enumerate(zip(row_labels, row_fracs)):
    y_bottom = y_top - rf
    x_left = 0.0
    for j, (cl, cf) in enumerate(zip(col_labels, col_fracs[i])):
        w = cf
        color = COLOR_ENRICHED if j == 0 else COLOR_DEPLETED
        ax.add_patch(plt.Rectangle(
            (x_left, y_bottom), w, rf - GAP*(i < len(row_fracs)-1),
            facecolor=color, edgecolor=EDGE, linewidth=1.8))
        ax.text(x_left + w/2, y_bottom + (rf-GAP)/2,
                f'{table[i, j]:,}', ha='center', va='center',
                fontsize=10, color='black')
        if i == 0:
            ax.text(x_left + w/2, y_top + 0.01, cl,
                    ha='center', va='bottom', fontsize=10)
        x_left += w
    ax.text(-0.05, y_bottom + rf/2, rl, ha='right', va='center',
            fontsize=10)
    y_top = y_bottom - GAP

# ========= 4. 标题与统计文字 =========
ax.text(-0.05, 1.16, 'Cardiac rhythm', fontsize=12, ha='left', va='top')
stats_txt = (f"Odds ratio = {OR:.2f}, 95% CI ({ci_low:.2f}–{ci_high:.2f})\n"
             f"Pearson's chi-squared test\n"
             f"{fmt_p(p)}")
ax.text(-0.05, -0.08, stats_txt, fontsize=10, ha='left', va='top')

ax.set_aspect('equal')              # ← 关键：x/y 数据单位等长，mosaic 为正方形
ax.set_xlim(-0.25, 1.05)
ax.set_ylim(-0.25, 1.20)
ax.axis('off')
plt.savefig(r'H:\keti\topic\plot\GSE238242\feat_idea4\along\enrichment_cell\mosaic_OR.pdf', dpi=300, bbox_inches='tight')
plt.show()
