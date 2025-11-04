# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from yzm_file import StaticMethod
import sciv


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


if __name__ == '__main__':
    print("run...")

    file = StaticMethod("compare")

    method_name: str = "sciv"

    legend_list = [method_name, f'{method_name}_en', 'SCAVENGE_en', 'SCAVENGE', 'g-chromVAR']
    self_legend_list = [method_name, "SCAVENGE", "g-chromVAR", "benchmark"]
    self_en_legend_list = [f"{method_name}_en", "SCAVENGE_en"]

    show_legend_list = {
        "all": legend_list,
        method_name: self_legend_list,
        f"{method_name}_en": self_en_legend_list
    }

    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369"
    base_path: str = "L:/keti/topic/result/GSE139369"
    # plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369"
    plot_path: str = "L:/keti/topic/plot/GSE139369"

    # trait_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility/PBMC/data"
    trait_path: str = r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\PBMC\data"
    traits_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
    traits_info.index = traits_info["f_trait_abbr_old"] + ", " + traits_info["f_author"]


    def _loop_(data_group, data, threshold: float, variant_size: int = 0, is_self: bool = False):
        self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
        scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
        gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()
        filter_info = ((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)) & (data_group.obs["count"] > variant_size)
        filter_info = filter_info & ()

        if is_self:
            filter_info = filter_info & (self_value > scavenge_value) & (self_value > gchromvar_value)
            filter_info = filter_info | (self_value > 0.75)

        filter_info_scavenge = filter_info & (scavenge_value < 0.4)
        data_loop_scavenge = data[filter_info_scavenge, :]
        loop_scavenge_traits = pd.merge(data_loop_scavenge.obs, traits_info, left_index=True, right_index=True, how="inner")
        loop_scavenge_traits = loop_scavenge_traits[traits_info.columns]
        loop_scavenge_traits.to_excel(os.path.join(trait_path, f"traits_{threshold}_{variant_size}_{is_self}_scavenge_poor.xlsx"), index=False)

        data_loop = data[filter_info, :]
        loop_traits = pd.merge(data_loop.obs, traits_info, left_index=True, right_index=True, how="inner")
        loop_traits = loop_traits[traits_info.columns]
        loop_traits.to_excel(os.path.join(trait_path, f"traits_{threshold}_{variant_size}_{is_self}.xlsx"), index=False)
        return data_loop


    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        name="score",
        output=f"{plot_path}/compare"
    )


    for _threshold_ in [0.4, 0.45, 0.5, 0.6, 0.7, 0.75]:
        for _variant_size_ in [0, 50]:

            def _filter_(data_group, data):
                return _loop_(data_group, data, _threshold_, _variant_size_)

            plot(
                score_file=f"{base_path}/data/trs_method_score.h5ad",
                score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
                name=f"score_{_threshold_}_{_variant_size_}",
                output=f"{plot_path}/compare",
                callback=_filter_
            )

    def _filter_top_(data_group, data):
        return _loop_(data_group, data, 0.45, 0, True)

    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        name="score_top",
        output=f"{plot_path}/compare",
        callback=_filter_top_
    )
