# -*- coding: UTF-8 -*-

import os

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


def causaldb_lc_ca110_4408_gwas_19853236_lift_over():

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

        return [split[0], split[1], other_cols[0], other_cols[1], "", other_cols[2], other_cols[3], other_cols[4], other_cols[5]]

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


if __name__ == '__main__':
    print("run...")

    file = StaticMethod()
    util = Util()

    input_path: str = "/mnt/h/keti/topic/comparison_result/scads/GWAS/GSE139369_ELM_sim_6"
    # input_path: str = "H:/keti/topic/comparison_result/scads/GWAS/GSE139369_ELM_sim_6"

    causaldb_lc_ca110_4408_gwas_19853236_lift_over()


