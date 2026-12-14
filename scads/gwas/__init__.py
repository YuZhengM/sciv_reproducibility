# -*- coding: UTF-8 -*-

import os

import numpy as np
import pandas as pd
from yzm_file import StaticMethod
from yzm_util import Util

SPACE_SUB_STR = "##########"
SPLIT_STR = "$$$$$$$$"

LIFT_OVER_PATH ="/mnt/f/software/liftOver"

def exec_str(path: str, filename: str, genome: str, genome_file: str) -> str:
    input_ = os.path.join(path, "input")
    output = os.path.join(path, f"output_{genome}")
    unmap = os.path.join(path, f"unmap_{genome}")
    file.makedirs(output)
    file.makedirs(unmap)
    return (f"{LIFT_OVER_PATH}/liftOver {os.path.join(input_, filename)} {LIFT_OVER_PATH}/{genome_file} "
            f"{os.path.join(output, filename)} {os.path.join(unmap, filename)}")


def gwas_19853236_lift_over():

    input_ = f"{input_path}/input"
    output_hg19 = f"{input_path}/output_hg19"
    result_hg19 = f"{input_path}/result_hg19"

    file.makedirs(input_)
    file.makedirs(output_hg19)
    file.makedirs(result_hg19)

    def process_input_line(line: str) -> list:
        split: list = line.split(" ")

        if split[0] == "CHR":
            return []

        return [
            "chr" + str(split[0]), split[1], str(int(split[1]) + 1),
            SPLIT_STR.join([split[4], split[5], split[3], split[2], split[7], str(float(split[4]) / float(split[5]))])
        ]

    def process_output_line(line: str) -> list:
        split: list = line.split("\t")
        other_cols: list = str(split[3]).split(SPLIT_STR)

        return [str(split[0])[3:], split[1], other_cols[0], other_cols[1], "-", other_cols[2], other_cols[3], other_cols[4], other_cols[5]]

    file.read_write_line(
        f"{input_path}/source/LYMPH.assoc",
        os.path.join(input_, "CAUSALdb_LC_CA110_4408_gwas.txt"),
        process_input_line
    )
    util.exec_command(
        exec_str(input_path, "CAUSALdb_LC_CA110_4408_gwas.txt", "hg19", "hg18ToHg19.over.chain.gz")
    )
    file.read_write_line(
        os.path.join(output_hg19, "CAUSALdb_LC_CA110_4408_gwas.txt"),
        os.path.join(result_hg19, "CAUSALdb_LC_CA110_4408_gwas.txt"),
        process_output_line,
        column=["chr", "pos", "beta", "se", "a0", "a1", "snp", "pval", "zscore"]
    )
    pd.read_table(os.path.join(result_hg19, "CAUSALdb_LC_CA110_4408_gwas.txt")).to_csv(
        os.path.join(result_hg19, "CAUSALdb_LC_CA110_4408_sumstats.txt.gz"), sep="\t", index=False, encoding="utf-8",
        lineterminator="\n", compression="gzip"
    )


def gwas_27863252_data():
    for filename, trait_label in gwas_27863252_filename_dict.items():
        print(f"Processing: {trait_label}  (source file: {filename})")

        result_file = os.path.join(input_path, "result_hg19", f"{trait_label}_sumstats.txt.gz")

        if os.path.exists(result_file):
            print(f"Result already exists, skipping: {result_file}\n")
            continue

        trait_gwas_data = pd.read_table(os.path.join(input_path, "source", filename), compression="gzip")

        sumstats = pd.DataFrame({
            "chr": trait_gwas_data["CHR"].astype(int),
            "pos": trait_gwas_data["POS"].astype(int),
            "beta": trait_gwas_data["Beta"].astype(float),
            "se": trait_gwas_data["se"].astype(float),
            "a0": trait_gwas_data["A2"],  # 非效应（参考）等位基因
            "a1": trait_gwas_data["A1"],  # 效应等位基因，与 Beta 对应
            "snp": trait_gwas_data["SNP"],
            "pval": trait_gwas_data["P"].astype(float),
        })

        # zscore = beta / se；防止 se=0 产生 inf
        sumstats["zscore"] = np.divide(
            sumstats["beta"], sumstats["se"],
            out=np.zeros(len(sumstats)), where=sumstats["se"] > 0
        )

        # 按您要求的列顺序输出
        sumstats = sumstats[["chr", "pos", "beta", "se", "a0", "a1", "snp", "pval", "zscore"]]
        sumstats.to_csv(
            result_file, sep="\t", index=False, encoding="utf-8",
            lineterminator="\n", compression="gzip"
        )


def gwas_28957414_29892013_31217584_32888493_data():

    # 说明：这批 EBI/GWAS Catalog 文件的 variant_id 大量为空（部分数据集不提供 rsID），
    # 而 S-LDSC 按 rsID 合并 sumstats，空值会全部失配。处理方式：
    #   - 已有合法 rsID（rs 开头）的位点：沿用原值；
    #   - variant_id 为空或非 rs 格式（如 chr:pos）的位点：
    #     按 chromosome + base_pair_location(hg19) + 等位基因集合 从 1000G bim 映射回 rsID；
    #   - 仍映射不到的位点丢弃（保留空 snp 会导致 scads 的 S-LDSC 合并失败）。
    # a0/a1/beta 保持原方向不翻转：S-LDSC 只用 Z^2，LDSC --h2 合并时会按 frq 自动对齐等位基因。

    # 1000G Phase3 plink bim 前缀（scads 参考数据 1000G_Phase3_plinkfiles.tgz 解压目录，hg19）
    # 按本地实际路径修改
    onekg_bim_pref = f"{onekg_plink_bim_path}/1000G.EUR.QC."

    # 一次性加载 22 条染色体的 bim（chr, rsid, pos, ref, alt），建立 chr+pos -> rsID 索引
    bim = pd.concat(
        [pd.read_csv(f"{onekg_bim_pref}{c}.bim", sep="\t", header=None,
                     names=["chr", "rsid", "cm", "pos", "ref", "alt"],
                     dtype={"chr": np.int64, "rsid": str, "pos": np.int64, "ref": str, "alt": str})
         for c in range(1, 23)],
        ignore_index=True,
    ).drop(columns="cm")
    bim["ref"] = bim["ref"].str.upper()
    bim["alt"] = bim["alt"].str.upper()

    for filename, trait_label in gwas_28957414_29892013_31217584_32888493_filename_dict.items():
        print(f"Processing: {trait_label}  (source file: {filename})")

        result_file = os.path.join(input_path, "result_hg19", f"{trait_label}_sumstats.txt.gz")

        if os.path.exists(result_file):
            print(f"Result already exists, skipping: {result_file}\n")
            continue

        trait_gwas_data = pd.read_table(os.path.join(input_path, "source", filename), low_memory=False, compression="gzip")
        n_total = len(trait_gwas_data)

        # 1. 过滤混入的表头行（p_value 非数值的行全部去掉）；
        #    注意：不再要求 variant_id 非空，空的位点后面按坐标补 rsID
        trait_gwas_data = trait_gwas_data[
            pd.to_numeric(trait_gwas_data["base_pair_location"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["chromosome"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["p_value"], errors="coerce").notna()
        ].reset_index(drop=True)

        trait_gwas_data["base_pair_location"] = pd.to_numeric(trait_gwas_data["base_pair_location"], errors="coerce")

        # 2. 映射为目标列
        sumstats = pd.DataFrame({
            "chr": trait_gwas_data["chromosome"].astype(np.int64),
            "pos": trait_gwas_data["base_pair_location"].astype(np.int64),
            "beta": trait_gwas_data["beta"].astype(float),
            "se": trait_gwas_data["standard_error"].astype(float),
            "a0": trait_gwas_data["other_allele"].astype(str).str.upper(),   # ALLELE0，参考等位基因
            "a1": trait_gwas_data["effect_allele"].astype(str).str.upper(),  # ALLELE1，效应等位基因（与 beta 对应）
            "snp": trait_gwas_data["variant_id"],
            "pval": trait_gwas_data["p_value"].astype(float),
        })

        # 3. 计算 zscore = beta / se（防止 se=0 产生 inf）
        sumstats["zscore"] = np.divide(
            sumstats["beta"], sumstats["se"],
            out=np.zeros(len(sumstats)), where=sumstats["se"] > 0
        )

        # 4. 归一化已有 variant_id：只保留 rs 开头的合法 rsID，其余（空/NaN/'-'/chr:pos 格式）视为待映射
        vid = sumstats["snp"].astype(str).str.strip()
        sumstats["snp"] = vid.mask(~vid.str.match(r"^rs\d+$", na=False), np.nan)
        n_has_rs = int(sumstats["snp"].notna().sum())

        # 5. 对无 rsID 的位点：按 chr+pos+等位基因集合（不区分方向）匹配 1000G bim 补 rsID
        n_multi = 0
        n_mapped = 0
        need_map = sumstats["snp"].isna()
        n_to_map = int(need_map.sum())
        if n_to_map > 0:
            sub = sumstats.loc[need_map, ["chr", "pos", "a0", "a1"]].copy()
            sub["_row"] = np.where(need_map)[0]
            mapped = sub.merge(bim, on=["chr", "pos"], how="left")
            mapped = mapped[
                ((mapped["a1"] == mapped["ref"]) & (mapped["a0"] == mapped["alt"])) |
                ((mapped["a1"] == mapped["alt"]) & (mapped["a0"] == mapped["ref"]))
            ]
            n_multi = int(mapped["_row"].duplicated().sum())  # 多等位位点匹配到多个 bim 行
            mapped = mapped.drop_duplicates("_row")

            got = mapped.loc[mapped["rsid"].notna(), ["_row", "rsid"]].set_index("_row")["rsid"]
            n_mapped = len(got)
            sumstats.loc[got.index, "snp"] = got.values

        # 6. 丢弃最终仍无 rsID 的位点与重复 rsID（S-LDSC 合并要求 rsID 唯一）
        n_unmapped = int(sumstats["snp"].isna().sum())
        sumstats = sumstats[sumstats["snp"].notna()].reset_index(drop=True)
        n_dup = int(sumstats["snp"].duplicated().sum())
        sumstats = sumstats.drop_duplicates("snp").reset_index(drop=True)

        # 7. 按要求的列顺序输出
        sumstats = sumstats[["chr", "pos", "beta", "se", "a0", "a1", "snp", "pval", "zscore"]]
        sumstats.to_csv(
            result_file, sep="\t", index=False, encoding="utf-8",
            lineterminator="\n", compression="gzip"
        )
        print(f"  raw: {n_total} -> kept: {len(sumstats)} "
              f"(had rsID: {n_has_rs}, to map: {n_to_map}, mapped-back: {n_mapped}, "
              f"unmapped: {n_unmapped}, dup rsID: {n_dup}, multi-allelic: {n_multi})")
        print(f"Done: {len(sumstats)} variants saved to {result_file}\n")


def gwas_31768069_data():
    # fastGWA (CAUSALdb) 源文件列: CHR SNP POS A1 A2 N AF1 BETA SE P
    #
    # 注意两点：
    # 1. SNP 列内嵌的是 GRCh38/hg38 坐标（如 1:941119:A:G），POS 列才是 hg19（如 876499），
    #    scads 参考数据为 hg19，因此坐标一律取 POS 列，无需 liftOver。
    # 2. SNP 列是 chr:pos:ref:alt 格式而非 rsID，S-LDSC 按 rsID 合并会全部失配，
    #    这里按 chr + pos(hg19) + 等位基因集合 从 1000G bim 中映射回 rsID。
    #    a0/a1/beta 保持原方向不翻转：S-LDSC 只用 Z^2，LDSC --h2 合并时会按 frq 自动对齐等位基因。

    # 1000G Phase3 plink bim 前缀（scads S-LDSC 参考数据 1000G_Phase3_plinkfiles.tgz 解压目录，hg19）
    # 按本地实际路径修改
    onekg_bim_pref = f"{onekg_plink_bim_path}/1000G.EUR.QC."

    # 一次性加载 22 条染色体的 bim（chr, rsid, pos, ref, alt），建立 chr+pos -> rsID 索引
    bim = pd.concat(
        [pd.read_csv(f"{onekg_bim_pref}{c}.bim", sep="\t", header=None,
                     names=["chr", "rsid", "cm", "pos", "ref", "alt"],
                     dtype={"chr": np.int64, "rsid": str, "pos": np.int64, "ref": str, "alt": str})
         for c in range(1, 23)], ignore_index=True,
    ).drop(columns="cm")
    bim["ref"] = bim["ref"].str.upper()
    bim["alt"] = bim["alt"].str.upper()

    for filename, trait_label in gwas_31768069_filename_dict.items():
        print(f"Processing: {trait_label}  (source file: {filename})")

        result_file = os.path.join(input_path, "result_hg19", f"{trait_label}_sumstats.txt.gz")

        if os.path.exists(result_file):
            print(f"Result already exists, skipping: {result_file}\n")
            continue

        trait_gwas_data = pd.read_table(os.path.join(input_path, "source", filename), compression="gzip", low_memory=False)
        n_total = len(trait_gwas_data)

        # 1. 过滤无效行：坐标/统计量为数值，等位基因是 ACGT 且 A1 != A2
        allele_ok = (
            trait_gwas_data["A1"].astype(str).str.upper().isin(["A", "C", "G", "T"]) &
            trait_gwas_data["A2"].astype(str).str.upper().isin(["A", "C", "G", "T"]) &
            (trait_gwas_data["A1"].astype(str).str.upper() != trait_gwas_data["A2"].astype(str).str.upper())
        )
        trait_gwas_data = trait_gwas_data[
            pd.to_numeric(trait_gwas_data["CHR"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["POS"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["BETA"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["SE"], errors="coerce").notna() &
            pd.to_numeric(trait_gwas_data["P"], errors="coerce").notna() &
            allele_ok
        ].reset_index(drop=True)

        # 2. 映射为目标列（坐标取 POS = hg19）
        sumstats = pd.DataFrame({
            "chr": trait_gwas_data["CHR"].astype(np.int64),
            "pos": trait_gwas_data["POS"].astype(np.int64),
            "beta": trait_gwas_data["BETA"].astype(float),
            "se": trait_gwas_data["SE"].astype(float),
            "a0": trait_gwas_data["A2"].astype(str).str.upper(),  # 非效应（参考）等位基因
            "a1": trait_gwas_data["A1"].astype(str).str.upper(),  # 效应等位基因，与 Beta 对应
            "pval": trait_gwas_data["P"].astype(float),
        })

        # zscore = beta / se；防止 se=0 产生 inf
        sumstats["zscore"] = np.divide(
            sumstats["beta"], sumstats["se"],
            out=np.zeros(len(sumstats)), where=sumstats["se"] > 0
        )

        # 3. 按 chr+pos 匹配 1000G bim，且等位基因集合一致（不区分方向），补全 rsID
        sumstats["_row"] = np.arange(len(sumstats))
        mapped = sumstats.merge(bim, on=["chr", "pos"], how="left")
        mapped = mapped[
            ((mapped["a1"] == mapped["ref"]) & (mapped["a0"] == mapped["alt"])) |
            ((mapped["a1"] == mapped["alt"]) & (mapped["a0"] == mapped["ref"]))
        ]
        n_multi = int(mapped["_row"].duplicated().sum())  # 多等位位点匹配到多个 bim 行
        mapped = mapped.drop_duplicates("_row")

        n_unmapped = int(mapped["rsid"].isna().sum())
        mapped = mapped[mapped["rsid"].notna()]

        n_dup = int(mapped["rsid"].duplicated().sum())  # 不同位点合并到同一 rsID
        mapped = mapped.drop_duplicates("rsid")

        sumstats = mapped.drop(columns="_row").reset_index(drop=True)

        # 4. 按要求的列顺序输出
        sumstats = sumstats[["chr", "pos", "beta", "se", "a0", "a1", "rsid", "pval", "zscore"]]
        sumstats = sumstats.rename(columns={"rsid": "snp"})
        sumstats.to_csv(
            result_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n", compression="gzip"
        )

        n_kept = len(sumstats)
        print(f"  raw: {n_total} -> kept: {n_kept} "
              f"(unmapped rsID: {n_unmapped}, dup rsID: {n_dup}, multi-allelic: {n_multi})")
        print(f"Done: {n_kept} variants saved to {result_file}\n")



if __name__ == '__main__':
    print("run...")

    file = StaticMethod()
    util = Util()

    input_path: str = "/mnt/h/keti/topic/comparison_result/scads/GWAS/GSE139369_ELM_sim_6"
    # input_path: str = "H:/keti/topic/comparison_result/scads/GWAS/GSE139369_ELM_sim_6"
    # onekg_plink_bim_path = "/public/home/lcq/yuzhengmin/data/software/scads/LDSCORE/1000G_EUR_Phase3_plink"
    onekg_plink_bim_path = "/mnt/f/software/scads/LDSCORE/1000G_EUR_Phase3_plink"

    # gwas_19853236_lift_over()

    gwas_27863252_filename_dict = {
        "lymph_N171643_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_LC_PH027_13790",
        "lymph_p_N171748_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_LPOWC_PH028_13071",
        "rbc_N172952_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_RBCC_PH043_13715",
        "rdw_N171529_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_RCDW_PH044_13030",
        "mono_N170721_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_MC_PH032_12519",
        "mono_p_N170494_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_MPOWC_PH033_13791",
        "ret_p_N170690_ukbb_ukbil_meta.tsv.gz": "CAUSALdb_RFORC_PH046_13806"
    }

    gwas_27863252_data()

    gwas_28957414_29892013_31217584_32888493_filename_dict = {
        "28957414-GCST006804-EFO_0005192-build37.f.tsv.gz": "CAUSALdb_RBCDW_GD00130_12523",
        "29892013-GCST90028994-EFO_0004587-Build37.f.tsv.gz": "CAUSALdb_WBCCL_GCST90028994_10989",
        "29892013-GCST90029002-EFO_0004305-Build37.f.tsv.gz": "CAUSALdb_RBCC_GCST90029002_11911",
        "29892013-GCST90029001-EFO_0005192-Build37.f.tsv.gz": "CAUSALdb_RCDW_GCST90029001_10974",
        "31217584-GCST008049-EFO_0004308-build37.f.tsv.gz": "CAUSALdb_WBCC_MR16913_13741",
        "32888493-GCST90002316-EFO_0004587-Build37.f.tsv.gz": "CAUSALdb_LC_GD01044_12036",
        "32888493-GCST90002317-EFO_0004587-Build37.f.tsv.gz": "CAUSALdb_LC_GD01045_11043",
        "32888493-GCST90002362-EFO_0007978-Build37.f.tsv.gz": "CAUSALdb_RBCC_GD01040_4276",
        "32888493-GCST90002363-EFO_0007978-Build37.f.tsv.gz": "CAUSALdb_RBCC_GD01041_13033",
        "32888493-GCST90002368-EFO_0005192-Build37.f.tsv.gz": "CAUSALdb_RCDW_GD01071_3550",
        "32888493-GCST90002341-EFO_0005091-Build37.f.tsv.gz": "CAUSALdb_MC_GD01019_12481",
        "32888493-GCST90002343-EFO_0005091-Build37.f.tsv.gz": "CAUSALdb_MC_GD01021_8786",
        "32888493-GCST90002339-EFO_0005091-Build37.f.tsv.gz": "CAUSALdb_MC_GD01067_12425",
        "32888493-GCST90002340-EFO_0005091-Build37.f.tsv.gz": "CAUSALdb_MC_GD01068_12065",
        "32888493-GCST90002374-EFO_0007988-Build37.f.tsv.gz": "CAUSALdb_WBCC_GD01077_13143",
        "32888494-GCST90002388-EFO_0004587-Build37.f.tsv.gz": "CAUSALdb_LC_GD01120_13280",
        "32888494-GCST90002389-EFO_0007993-Build37.f.tsv.gz": "CAUSALdb_LPOL_GD01121_11402",
        "32888494-GCST90002403-EFO_0004305-Build37.f.tsv.gz": "CAUSALdb_EC_GD01135_13655",
        "32888494-GCST90002404-EFO_0005192-Build37.f.tsv.gz": "CAUSALdb_RBCDW_GD01107_10939",
        "GCST90002393_buildGRCh37.tsv.gz": "CAUSALdb_MC_GD01125_10836",
        "32888494-GCST90002394-EFO_0007989-Build37.f.tsv.gz": "CAUSALdb_MPOL_GD01126_13713",
        "32929287-GCST90001907-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONCTC_GD01640_606",
        "32929287-GCST90001924-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01513_8894",
        "32929287-GCST90001931-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCTC_GD01498_4452",
        "32929287-GCST90001894-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01480_8574",
        "32929287-GCST90001898-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCTC_GD01484_5571",
        "32929287-GCST90001890-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCRCTC_GD01476_2432",
        "32929287-GCST90001861-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01447_7880",
        "32929287-GCST90001860-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01446_7283",
        "32929287-GCST90001867-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCTC_GD01453_8282",
        "32929287-GCST90001845-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCRCTC_GD01534_6926",
        "32929287-GCST90001858-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCRCTC_GD01444_467",
        "32929287-GCST90001841-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCMCTC_GD01530_8698",
        "32929287-GCST90001843-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COEMCTC_GD01532_8422",
        "32929287-GCST90001842-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONCTC_GD01531_1400",
        "32929287-GCST90002032-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01412_10909",
        "32929287-GCST90002062-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01392_1844",
        "32929287-GCST90002022-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCTC_GD01908_5262",
        "32929287-GCST90001876-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HOCMCTC_GD01462_5758",
        "32929287-GCST90001611-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCDTCL_GD01322_11200",
        "32929287-GCST90001610-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCDTCL_GD01321_12285",
        "32929287-GCST90001601-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_LAC_GD01312_7924",
        "32929287-GCST90001686-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTCCTC_GD01222_11299",
        "32929287-GCST90001687-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTCAC_GD01223_12720",
        "32929287-GCST90001690-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCRCTCAC_GD01226_12601",
        "32929287-GCST90001846-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCMCTC_GD01535_3427",
        "32929287-GCST90001839-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COEMCTC_GD01528_2",
        "32929287-GCST90001562-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CRCTCTC_GD01823_5960",
        "32929287-GCST90001560-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CRCTCAC_GD01821_7616",
        "32929287-GCST90002120-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01700_1066",
        "32929287-GCST90002118-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCRCTC_GD01698_11785",
        "32929287-GCST90002121-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01701_12462",
        "32929287-GCST90002058-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCTC_GD01413_2449",
        "32929287-GCST90002056-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COEMCTC_GD01436_12571",
        "32929287-GCST90002060-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COHDCTC_GD01390_1619",
        "32929287-GCST90002055-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONCTC_GD01435_7120",
        "32929287-GCST90001614-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CACDTCL_GD01325_8236",
        "32929287-GCST90001555-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_EMCTCCTC_GD01816_8052",
        "32929287-GCST90001627-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDCTCAC_GD01337_4509",
        "32929287-GCST90001553-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_NCTCTC_GD01814_12234",
        "32929287-GCST90001551-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_NCTCAC_GD01812_13698",
        "32929287-GCST90001661-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCDTCTC_GD01297_1641",
        "32929287-GCST90001665-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCRCDTCCDTC_GD01301_5775",
        "32929287-GCST90001664-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCRCDTCTC_GD01300_2724",
        "32929287-GCST90001666-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCRCDTCAC_GD01302_8604",
        "32929287-GCST90001596-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CDTCAC_GD01381_3826",
        "32929287-GCST90001997-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCOCCM_GD01933_6016",
        "32929287-GCST90001983-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01919_4219",
        "32929287-GCST90002004-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01890_5472",
        "32929287-GCST90001992-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01928_2644",
        "32929287-GCST90001586-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCMM_GD01371_819",
        "32929287-GCST90001582-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCMAC_GD01367_2803",
        "32929287-GCST90001585-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCMM_GD01370_7491",
        "32929287-GCST90001580-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCMAC_GD01365_4494",
        "32929287-GCST90001980-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01916_4253",
        "32929287-GCST90001981-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01917_2265",
        "32929287-GCST90001988-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDOCCM_GD01924_4883",
        "32929287-GCST90002007-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDOCCM_GD01893_13132",
        "32929287-GCST90001991-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDOCM_GD01927_12287",
        "32929287-GCST90001993-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_POCCM_GD01929_1354",
        "32929287-GCST90002074-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_SAOCM_GD01404_2504",
        "32929287-GCST90001704-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_BROICBC_GD01265_11223",
        "32929287-GCST90001713-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_BROICBC_GD01274_6881",
        "32929287-GCST90001743-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COBC_GD01254_9122",
        "32929287-GCST90001910-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COBC_GD01499_5181",
        "32929287-GCST90001775-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COBC_GD01639_6762",
        "32929287-GCST90001745-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCBC_GD01256_11623",
        "32929287-GCST90001777-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCBC_GD01591_12774",
        "32929287-GCST90001798-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCBC_GD01612_10017",
        "32929287-GCST90001762-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COIBC_GD01626_5051",
        "32929287-GCST90001746-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01257_5425",
        "32929287-GCST90001747-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01258_834",
        "32929287-GCST90001748-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01259_8884",
        "32929287-GCST90001779-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01593_6405",
        "32929287-GCST90001780-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01594_193",
        "32929287-GCST90001800-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01614_2830",
        "32929287-GCST90001751-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01615_832",
        "32929287-GCST90001768-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01632_5345",
        "32929287-GCST90001730-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICDBC_GD01241_443",
        "32929287-GCST90001804-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICDBC_GD01568_9606",
        "32929287-GCST90001789-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICDBC_GD01603_10503",
        "32929287-GCST90001752-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICDBC_GD01616_11354",
        "32929287-GCST90001749-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICNBC_GD01260_1518",
        "32929287-GCST90001801-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICUMBC_GD01565_2531",
        "32929287-GCST90001805-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COMBC_GD01569_4842",
        "32929287-GCST90001790-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COMBC_GD01604_5225",
        "32929287-GCST90001791-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONMBC_GD01605_997",
        "32929287-GCST90001759-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONMBC_GD01623_566",
        "32929287-GCST90001808-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COSMBC_GD01572_5835",
        "32929287-GCST90001761-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COSMBC_GD01625_3671",
        "32929287-GCST90001763-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COTBC_GD01627_163",
        "32929287-GCST90001774-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COTBC_GD01638_2322",
        "32929287-GCST90001806-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COUMBC_GD01570_7639",
        "32929287-GCST90001792-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COUMBC_GD01606_6780",
        "32929287-GCST90001760-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COUMBC_GD01624_11100",
        "32929287-GCST90002116-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDOBC_GD01696_12569",
        "32929287-GCST90001392-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCAC_GD01703_2618",
        "32929287-GCST90001820-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICBC_GD01584_11136",
        "32929287-GCST90001824-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICBC_GD01588_11969",
        "32929287-GCST90001825-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICDBC_GD01589_12768",
        "32929287-GCST90001823-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICUMBC_GD01587_730",
        "32929287-GCST90001828-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOTBC_GD01517_11964",
        "32929287-GCST90001826-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOUMBC_GD01515_11164",
        "32929287-GCST90001577-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_TBCAC_GD01362_10650",
        "32929287-GCST90001885-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCOHDNK_GD01471_1994",
        "32929287-GCST90001883-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCONKT_GD01469_5127",
        "32929287-GCST90001911-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CONK_GD01644_4759",
        "32929287-GCST90001969-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_FAONK_GD01558_1686",
        "32929287-GCST90001926-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COG_GD01493_2731",
        "32929287-GCST90001966-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_FAOG_GD01555_10183",
        "32929287-GCST90001476-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDML_GD01737_8233",
        "32929287-GCST90001475-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_HDMM_GD01811_11150",
        "32929287-GCST90001998-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_POCCM_GD01934_10326",
        "32929287-GCST90001986-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCM_GD01922_2816",
        "32929287-GCST90001784-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICDBC_GD01598_8811",
        "32929287-GCST90001794-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COIBC_GD01608_3447",
        "32929287-GCST90001778-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COICBC_GD01592_8261",
        "32929287-GCST90001412-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCAC_GD01873_11669",
        "32929287-GCST90001418-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCBCAC_GD01879_6962",
        "32929287-GCST90001442-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCBCL_GD01853_2942",
        "32929287-GCST90001821-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICBC_GD01585_12307",
        "32929287-GCST90001439-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCL_GD01850_1768",
        "32929287-GCST90001827-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOIBC_GD01516_7465",
        "32929287-GCST90001424-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IBCL_GD01885_4725",
        "32929287-GCST90001822-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_IOICBC_GD01586_1728",
        "32929287-GCST90001395-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCBC_GD01706_1742",
        "32929287-GCST90001396-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCAC_GD01707_10214",
        "32929287-GCST90001425-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCL_GD01886_3657",
        "32929287-GCST90001431-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_ICBCL_GD01842_1416",
        "32929287-GCST90001538-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CMCTCCTC_GD01774_8297",
        "32929287-GCST90001539-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CMCTCTC_GD01775_255",
        "32929287-GCST90001660-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTCAC_GD01296_11130",
        "32929287-GCST90001961-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01550_12735",
        "32929287-GCST90001962-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCCTC_GD01551_2312",
        "32929287-GCST90001595-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTCTC_GD01380_2078",
        "32929287-GCST90001594-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTCAC_GD01379_2907",
        "32929287-GCST90001589-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_CCTC_GD01374_4487",
        "32929287-GCST90001602-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_LL_GD01313_6854",
        "32929287-GCST90002054-EFO_0007937-Build37.f.tsv.gz": "CAUSALdb_COCMCTC_GD01434_12293",
    }

    gwas_28957414_29892013_31217584_32888493_data()

    gwas_31768069_filename_dict = {
        "30120.v1.1.fastGWA.gz": "CAUSALdb_LC_FG01810_13092",
        "30180.v1.1.fastGWA.gz": "CAUSALdb_LP_FG01816_12426",
        "30010.v1.1.fastGWA.gz": "CAUSALdb_RBCEC_FG01798_13809",
        "30070.v1.1.fastGWA.gz": "CAUSALdb_RBCEDW_FG01805_13815",
        "30130.v1.1.fastGWA.gz": "CAUSALdb_MC_FG01811_13124",
        "30190.v1.1.fastGWA.gz": "CAUSALdb_MP_FG01817_13175",
    }

    gwas_31768069_data()

    """
    mv CAUSALdb_WBCCL_GCST90028994_10989_sumstats.txt.gz CAUSALdb_WBCCL_GCST90028994_10989_sumstats_duplicate_snp.txt.gz
    zcat CAUSALdb_WBCCL_GCST90028994_10989_sumstats_duplicate_snp.txt.gz | awk -F'\t' 'NR==1 {print; next} {key=$1"_"$2; if (!seen[key]++) print}' | gzip > CAUSALdb_WBCCL_GCST90028994_10989_sumstats.txt.gz
    """
