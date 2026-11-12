# -*- coding: UTF-8 -*-

import os

import numpy as np
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors

def plot_position_variant(df, start: int, end: int, output_pdf: str):
    df['position'] = df['position'].astype(int)
    df['pvalue'] = df['pvalue'].astype(float)
    sub = df[(df['position'] >= start) & (df['position'] <= end)].sort_values('position').copy()

    print(f"总位点数: {len(df)}, 区域内位点数: {len(sub)}")

    sub['neg_log_p'] = -np.log10(sub['pvalue'].clip(lower=1e-300))

    # ==================== 断轴设置 ====================
    Y_BREAK_LO = (0, 0.04)      # 下段范围：放大低 PP 区域
    Y_BREAK_HI = (0.92, 0.94)   # 上段范围：主信号
    GAP = 0.035                # 两段之间视觉间隙比例

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, sharex=True, figsize=(6, 2.5),
        gridspec_kw={'height_ratios': [Y_BREAK_HI[1] - Y_BREAK_HI[0],
                                       Y_BREAK_LO[1] - Y_BREAK_LO[0]],
                     'hspace': 0.08}
    )

    # 颜色映射
    vmin, vmax = sub['neg_log_p'].min(), sub['neg_log_p'].max()
    cmap = plt.get_cmap('viridis')
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)

    # 两个子图分别画（同一份数据，各自裁剪 y 范围）
    for ax, (ylo, yhi) in [(ax_top, Y_BREAK_HI), (ax_bot, Y_BREAK_LO)]:
        mask = (sub['pp'] >= ylo - (yhi - ylo) * 0.5) & (sub['pp'] <= yhi + (yhi - ylo) * 0.5)
        plot_df = sub[mask]
        ax.scatter(plot_df['position'], plot_df['pp'], s=60,
                   c=plot_df['neg_log_p'], cmap=cmap, norm=norm,
                   edgecolors='none', zorder=3)
        ax.set_ylim(ylo, yhi)
        ax.grid(axis='y', linestyle='--', alpha=0.4)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    # colorbar（挂在顶部子图）
    sc = ax_top.collections[0]
    cbar = fig.colorbar(sc, ax=[ax_top, ax_bot], pad=0.01, fraction=0.04)
    cbar.set_label('-log10(p-value)', fontsize=10)

    # 标注 PP 最高的 5 个位点（标在所属子图上）
    top5 = sub.nlargest(5, 'pp')
    for _, row in top5.iterrows():
        target_ax = ax_top if row['pp'] >= Y_BREAK_HI[0] else ax_bot
        target_ax.annotate(row['rsId'], (row['position'], row['pp']),
                           textcoords="offset points", xytext=(0, 6),
                           ha='center', fontsize=7, color='#b2182b')

    # 断轴标记（斜线缺口）
    d = 0.012
    kwargs = dict(transform=ax_top.transAxes, color='k', clip_on=False, lw=1)
    ax_top.plot((-d, +d), (-GAP, +GAP), **kwargs)
    ax_top.plot((1 - d, 1 + d), (-GAP, +GAP), **kwargs)
    kwargs.update(transform=ax_bot.transAxes)
    ax_bot.plot((-d, +d), (1 - GAP, 1 + GAP), **kwargs)
    ax_bot.plot((1 - d, 1 + d), (1 - GAP, 1 + GAP), **kwargs)

    # 隐藏中间衔接处的横线
    ax_top.spines['bottom'].set_visible(False)
    ax_bot.spines['top'].set_visible(False)
    ax_top.tick_params(bottom=False)

    # 坐标轴
    ax_bot.set_xlim(start, end)
    ax_bot.set_xlabel("Position on chr15 (bp)", fontsize=11)
    fig.text(0.02, 0.5, "PP (posterior probability)", va='center', rotation='vertical', fontsize=11)
    fig.suptitle(f"chr15: {start:,}-{end:,}  SNV PP values scatter (MIS)", fontsize=12, y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(output_pdf, bbox_inches='tight', pad_inches=0.1)
    plt.close()


if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("TCGA")

    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/mnt/h/keti"
    base_path: str = "H:/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"

    plot_output = f"{base_path}/topic/plot/TCGA/feat/trait"

    _output_ = os.path.join(plot_output, "variant")
    file.makedirs(_output_)

    mis_variant_info = sciv.tl.list_trait_info_data("trait_id_7011", "hg38", "finemap")
    variant_labels = mis_variant_info[mis_variant_info["pp"] >= 0.5]["rsId"].tolist()

    mis_variant_info["position"] = mis_variant_info["position"].astype(int)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(6, 2))
    ax = sciv.pl.manhattan(
        df=mis_variant_info,
        y="pp",
        groupby="chr",
        label="rsId",
        labels=variant_labels,
        size=6,
        y_limit=(0, 1.02),
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65)
    sciv.ul.plot_end(title="MIS", x_name="Chromosome", y_name="PP", output=f"{_output_}/manhattan_mis.pdf")

    plot_position_variant(
        df=mis_variant_info,
        start=27999357,
        end=28199358,
        output_pdf=f"{_output_}/manhattan_mis_position.pdf",
    )
