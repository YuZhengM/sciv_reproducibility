import matplotlib.pyplot as plt
import numpy as np

cts = ['Atrial CM', 'Conduction', 'Vent. CM', 'Fibroblast', 'Endothelial', 'SMC']
ors = np.array([2.16, 2.41, 1.62, 1.05, 0.94, 1.12])
lo  = ors / 1.15   # 示意 CI
hi  = ors * 1.15

fig, ax = plt.subplots(figsize=(3.4, 3.2))
y = np.arange(len(cts))[::-1]

ax.axvline(1, color='black', lw=1)
# OR>1 背景淡蓝，OR<1 淡红
ax.axvspan(1, 4, color='#4878B0', alpha=0.08)
ax.axvspan(0.25, 1, color='#C0504D', alpha=0.08)

colors = ['#4878B0' if o > 1 else '#C0504D' for o in ors]
ax.hlines(y, lo, hi, color=colors, lw=2.5)
ax.plot(ors, y, 'o', color='black', markersize=5, zorder=3)

for yi, o in zip(y, ors):
    ax.text(o, yi + 0.28, f'{o:.2f}', ha='center', fontsize=9)

ax.set_yticks(y); ax.set_yticklabels(cts, fontsize=10)
ax.set_xlabel('OR (Enriched in AF)', fontsize=11)
ax.set_xscale('log')
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.tick_params(axis='y', length=0)

plt.tight_layout()
plt.savefig('pointrange_celltypes.pdf', dpi=300)
plt.show()
