# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from yzm_file import StaticMethod
import sciv


def plot_resolution(score_file: str, output: str, threshold: float = 0.5, y_limit=(0.6, 1), variant_size: int = 650):
    file.makedirs(output)
    data = pd.read_table(score_file)
    indicator_list = [f'{method_name}_accuracy', f'{method_name}_recall', f'{method_name}_f1', f'{method_name}_auroc', f'{method_name}_auprc']

    resolutions = data["resolution"].unique()

    trait_id_list = []

    for resolution in resolutions:
        resolution_data = data[data["resolution"] == resolution]
        ref_score = None
        for indicator in indicator_list:
            if ref_score is None:
                ref_score = data[indicator]
            else:
                ref_score += data[indicator]
        ref_score /= len(indicator_list)
        resolution_data_id = resolution_data[ref_score > threshold]["id"]
        trait_id_list.extend(resolution_data_id.tolist())
        trait_id_list = list(set(trait_id_list))

    print(len(trait_id_list))

    data = data[(data["id"].isin(trait_id_list)) & (data["count"] > variant_size)]

    data_list = []

    data_columns = ["id", "resolution"]
    new_data_columns = ["id", "resolution", "score"]

    for indicator in indicator_list:
        data_columns_tmp = data_columns.copy()
        data_columns_tmp.append(indicator)
        data_tmp = data[data_columns_tmp]
        data_tmp.columns = new_data_columns
        data_tmp.insert(2, "indicator", indicator)
        data_list.append(data_tmp)

    new_data = pd.concat(data_list, axis=0, ignore_index=True)

    sciv.pl.stability_line(
        new_data,
        width=5,
        x="resolution",
        y="score",
        x_name="Noise",
        y_name="Score",
        label="indicator",
        legend="Indicator",
        y_limit=y_limit,
        legend_list=indicator_list,
        output=os.path.join(output, f"score_resolution_{method_name}_{threshold}_{variant_size}.pdf")
    )


def plot(score_file: str, score_group_file: str, name: str, output: str, callback=None):
    data = sciv.fl.read_h5ad(score_file)
    data_group = sciv.fl.read_h5ad(score_group_file)

    if callback is not None:
        data = callback(data_group, data)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    df = sciv.pp.adata_map_df(data)

    """
    p-value annotation legend:
          ns: 5.00e-02 < p <= 1.00e+00
           *: 1.00e-02 < p <= 5.00e-02
          **: 1.00e-03 < p <= 1.00e-02
         ***: 1.00e-04 < p <= 1.00e-03
        ****: p <= 1.00e-04
    ci: 95
    """
    # indicator
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_legend_list,
        legend_list=self_legend_list,
        width=3.5,
        height=2,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        # anchor=method_name,
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}.pdf")
    )
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_en_legend_list,
        legend_list=self_en_legend_list,
        width=1.8,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Indicator",
        y_name="Score",
        # anchor=f"{method_name}_en",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en.pdf")
    )
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_ablation_legend_list,
        legend_list=self_ablation_legend_list,
        width=3.8,
        height=2,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        y_limit=(0.0, 1),
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_ablation.pdf")
    )
    sciv.pl.bar_significance(
        df, x="score_labels", y="value", hue="sub_label",
        legend="Method",
        hue_order=self_en_ablation_legend_list,
        legend_list=self_en_ablation_legend_list,
        width=3,
        height=1.5,
        ci=95,
        y_limit=(0, 1),
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_ablation.pdf")
    )
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_all_legend_list,
        legend_list=self_all_legend_list,
        width=4,
        height=1.3,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_all_ablation.pdf")
    )
    sciv.pl.bar_significance(
        df, x="score_labels", y="value", hue="sub_label",
        legend="Method",
        hue_order=self_en_all_legend_list,
        legend_list=self_en_all_legend_list,
        width=4,
        height=1.3,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        # anchor=f"{method_name}_en",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_all_ablation.pdf")
    )

    # score_group = data_group[data_group.obs.sort_values("labels").index]
    # sciv.pl.heatmap(score_group, height=15, width=10, annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_mean_heatmap.pdf"))
    # sciv.pl.heatmap(score_group, height=15, width=10, layer="sum", annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_sum_heatmap.pdf"))

    # trait
    traits_order = {t: traits.index(t) for t in traits}

    df_trait_sort = df[df["x_index"].isin(traits)]
    df_trait_sort.sort_values(by='x_index', key=lambda x: x.map(traits_order), inplace=True)
    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    print(df_trait_sort_bar)

    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_legend_list,
        width=3.2,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_traits.pdf")
    )

    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_en_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_en_legend_list,
        width=1.5,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_traits.pdf")
    )


def plot_noise(adata_file: str, data_file: str, name: str, output: str):

    adata = sciv.fl.read_h5ad(adata_file)
    stability_data = pd.read_table(data_file, header=0)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    sciv.pl.heatmap(adata.T, width=8.5, height=3.2, square=False, annot=True, x_name="Noise", y_name="Indicator", output=os.path.join(new_output, f"score_noise_mean_heatmap.pdf"))

    need_stability_data = stability_data[stability_data["noise"] <= 0.85]
    x_ticks = np.round(np.linspace(0, 0.95, 20), 2)
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}.pdf"))
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en.pdf"))
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_ablation_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_ablation.pdf"))
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_all_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_all.pdf"))
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_ablation_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en_ablation.pdf"))
    sciv.pl.stability_line(need_stability_data, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_all_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en_all.pdf"))


def variant_size_plot(score_group_file: str, output: str, threshold: float = 0, variant_sizes: list = None):

    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].layers["min"], is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].layers["min"], is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].layers["min"], is_array=True).flatten()
    data_group = data_group[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)), :]

    _traits_info_ = data_group.obs.copy()
    print(_traits_info_.columns)

    if variant_sizes is None:
        variant_sizes = range(50, 1001, 50)

    score_group_data_list = []

    for variant_size in variant_sizes:
        print(f"Starting (variant size: {variant_size})")
        traits_info_need = _traits_info_[_traits_info_["count"] >= variant_size]
        score_group_need = data_group[traits_info_need.index, :]
        score_group_data = sciv.pp.adata_map_df(score_group_need)
        score_group_data["variant_size"] = variant_size
        score_group_data_list.append(score_group_data)

    score_group_all_data = pd.concat(score_group_data_list, axis=0, ignore_index=True)
    sciv.pl.stability_line(
        score_group_all_data,
        width=7,
        x="variant_size",
        y="value",
        label="sub_label",
        x_ticks=np.array(variant_sizes),
        x_name="Minimum number of variants",
        x_name_rotation=0,
        y_name="Score",
        legend="Method",
        legend_list=self_legend_list,
        output=os.path.join(new_output, f"score_variant_size_{method_name}_{threshold}.pdf")
    )


def score_trait_count(score_group_file: str, output: str, threshold: float = 0, variant_size: int = 0):
    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].layers["min"], is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].layers["min"], is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].layers["min"], is_array=True).flatten()

    gchromvar_value_max = gchromvar_value.max()
    print(f"g-chromVAR max value: {gchromvar_value_max}")

    self_data = data_group[(self_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()
    scavenge_data = data_group[(scavenge_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()
    gchromvar_data = data_group[(gchromvar_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()

    if gchromvar_value_max >= threshold:
        sciv.pl.three_venn(
            self_data, scavenge_data, gchromvar_data,
            method_name.upper(), "SCAVENGE", "g-chromVAR",
            output=os.path.join(new_output, f"score_trait_count_{method_name}_{threshold}_{variant_size}.pdf")
        )
    else:
        sciv.pl.two_venn(
            self_data, scavenge_data, method_name.upper(), "SCAVENGE",
            output=os.path.join(new_output, f"score_trait_count_{method_name}_{threshold}_{variant_size}.pdf")
        )


def score_trait_advantage_count(score_group_file: str, output: str, threshold: float = 0, variant_size: int = 0):
    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].layers["min"], is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].layers["min"], is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].layers["min"], is_array=True).flatten()
    data_group = data_group[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)) & (data_group.obs["count"] > variant_size), :]

    self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()

    _size1_ = np.count_nonzero(self_value >= scavenge_value)
    _size2_ = np.count_nonzero(self_value >= gchromvar_value)

    sciv.pl.base_pie(
        [_size1_, self_value.size - _size1_],
        labels=[method_name.upper(), "SCAVENGE"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_scavenge_{threshold}_{variant_size}.pdf")
    )

    sciv.pl.base_pie(
        [_size2_, self_value.size - _size2_],
        labels=[method_name.upper(), "g-chromVAR"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_gchromvar_{threshold}_{variant_size}.pdf")
    )


if __name__ == '__main__':
    print("run...")

    file = StaticMethod("compare")

    method_name: str = "sciv"

    legend_list = [method_name, f'{method_name}_ncw', f'{method_name}_nsw', f'{method_name}_ncsw', f'{method_name}_en', f'{method_name}_en_ncw', f'{method_name}_en_nsw', f'{method_name}_en_ncsw', 'SCAVENGE_en', 'SCAVENGE', 'g-chromVAR', 'benchmark']
    self_legend_list = [method_name, "SCAVENGE", "g-chromVAR", "benchmark"]
    self_en_legend_list = [f"{method_name}_en", "SCAVENGE_en"]
    self_ablation_legend_list = [method_name, f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw"]
    self_all_legend_list = [method_name, f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw", "g-chromVAR", "SCAVENGE", "benchmark"]

    self_en_ablation_legend_list = [f"{method_name}_en", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw"]
    self_en_all_legend_list = [f"{method_name}_en", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw", "SCAVENGE_en"]

    show_legend_list = {
        "all": legend_list,
        method_name: self_legend_list,
        f"{method_name}_en": self_en_legend_list,
        f"{method_name}_ablation": self_ablation_legend_list,
        f"{method_name}_all_ablation": self_all_legend_list,
        f"{method_name}_en_ablation": self_en_ablation_legend_list,
        f"{method_name}_en_all_ablation": self_en_all_legend_list,
    }

    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim"
    base_path: str = "L:/keti/topic/result/GSE139369_ELM_sim"
    # plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim"
    plot_path: str = "L:/keti/topic/plot/GSE139369_ELM_sim"

    # trait_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility/simulate/PBMC/data"
    trait_path: str = r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\simulate\PBMC\data"
    traits_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
    traits_info.index = traits_info["f_trait_abbr"] + ", " + traits_info["f_author"]


    def _loop_(data_group, data, threshold: float, variant_size: int):
        self_value = sciv.ul.to_dense(data_group[:, method_name].layers["min"], is_array=True).flatten()
        scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].layers["min"], is_array=True).flatten()
        gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].layers["min"], is_array=True).flatten()
        data_loop = data[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)) & (data_group.obs["count"] > variant_size), :]
        loop_traits = pd.merge(data_loop.obs, traits_info, left_index=True, right_index=True, how="inner")
        loop_traits = loop_traits[traits_info.columns]
        loop_traits.to_excel(os.path.join(trait_path, f"traits_{threshold}_{variant_size}.xlsx"), index=False)
        return data_loop


    threshold_value: float = 0.5
    variant_size_value: int = 100

    variant_size_list: list = list(range(0, 51, 10))
    variant_size_list.extend(list(range(50, 1001, 50)))

    variant_size_plot(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        variant_sizes=variant_size_list
    )

    variant_size_plot(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_sizes=variant_size_list
    )

    threshold_list: list = [0, threshold_value]
    variant_size_threshold_list: list = [0, variant_size_value]

    for _threshold_ in threshold_list:
        for _variant_size_ in variant_size_threshold_list:
            plot_resolution(
                score_file=f"{base_path}/data/trs_resolution_data.txt",
                output=f"{plot_path}/resolution",
                threshold=_threshold_,
                y_limit=(0.3, 1),
                variant_size=_variant_size_
            )

    score_trait_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=0
    )

    score_trait_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare"
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )


    def _loop5_(data_group, data):
        return _loop_(data_group, data, threshold_value, variant_size_value)


    traits = [
        "CD14+_GD01933, Orrù V. et al",
        "RDW_GD01071, Chen MH. et al",
        "LC_GD01120, Vuckovic D. et al",
        "CD8+_GD01821, Orrù V. et al"
    ]

    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        name="score",
        output=f"{plot_path}/compare"
    )

    """
    This result plots are the main text images of the article
    """
    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        name="score_loop5",
        output=f"{plot_path}/compare",
        callback=_loop5_
    )

    for sheet_name in ["Loop4", "Loop5"]:
        plot_noise(
            adata_file=f"{base_path}/data/trs_method_score_stability_{sheet_name}.h5ad",
            data_file=f"{base_path}/data/trs_method_score_stability_{sheet_name}.txt",
            name=f"score_stability_{sheet_name}",
            output=f"{plot_path}/compare"
        )

    noise_rates = np.array(range(1, 20)) / 20

    for noise in noise_rates:
        plot(
            score_file=f"{base_path}/data_{noise}/trs_method_score.h5ad",
            score_group_file=f"{base_path}/data_{noise}/trs_method_score_group.h5ad",
            name=f"score_{noise}",
            output=f"{plot_path}/compare",
            callback=_loop5_
        )
