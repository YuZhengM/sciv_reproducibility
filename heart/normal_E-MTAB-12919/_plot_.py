# -*- coding: UTF-8 -*-

import colorsys
import os.path

import numpy as np
import pandas as pd
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, anno_label, ClusterMapPlotter
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("normal_E-MTAB-12919")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var.index = adata.var["f_trait_code"]
    return adata


base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat"

file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{data_path}/difference/trait_info_filtered_use.xlsx"

trait_info = pd.read_excel(f"{data_path}/difference/trait_info_filtered.xlsx")
f_trait_code_list = [
    # Adip1
    'CAUSALdb_LDLCAEGAFAAS_DB562_9247', 'CAUSALdb_RLCAEG_DB648_9013', 'CAUSALdb_PA_PH085_7764',
    'CAUSALdb_TOFOUICUOSM_FG03708_6612', 'CAUSALdb_TOBMSOOBM_PE01426_22',
    # Adip3
    'CAUSALdb_WHRINS_PH267_4835', 'CAUSALdb_TOSUOBCCLPMOBC_PE01304_9698',
    # AVN_P_cell
    'CAUSALdb_OCC_PE01179_7474', 'CAUSALdb_CS_GCST90104546_5937', 'CAUSALdb_NIC_F901165_5807',
    'CAUSALdb_TMCS_PE00710_9916', 'CAUSALdb_TMCS_FG04458_9292', 'CAUSALdb_amiodarone_PE06820_10393',
    'CAUSALdb_flecainide_PE06988_8773', 'CAUSALdb_TMCF_PE00775_5014', 'CAUSALdb_TMCF_FG04449_3844',
    'FinnGen_I9_NONISCHCARDMYOP_618',
    # SAN_P_cell
    'CAUSALdb_MI_PA00494_8159', 'CAUSALdb_OPMOKPTAOAWN_PE02306_5532', 'CAUSALdb_rivaroxaban_PE07152_5167',
    'CAUSALdb_ACFXI_PE06834_1188',
    # aCM1
    'CAUSALdb_DBP_MR02491_10208', 'CAUSALdb_DBP_OT279_724',
    # aCM2
    'CAUSALdb_PD_PE03962_779', 'CAUSALdb_PI_MR33487_8119', 'CAUSALdb_HR_MR03687_4882',
    'CAUSALdb_EHR_BE222_6260', 'CAUSALdb_PRDBPM_MR36690_4572', 'CAUSALdb_PRDBPM_PE04476_2120',
    'CAUSALdb_NTPBNPL_GD02071_3988', 'CAUSALdb_SNDB_PE06041_8686', 'CAUSALdb_CD_F901132_5822',
    'CAUSALdb_HFS_F901139_5509', 'CAUSALdb_HFSMCE_F901145_2402', 'CAUSALdb_ACHF_F901140_9206',
    'CAUSALdb_QCMOCS_PE05128_3689', 'CAUSALdb_CSHSD_PE06636_10188', 'CAUSALdb_LVSM_GD01009_8370',
    'CAUSALdb_LVSM_GD01010_586', 'CAUSALdb_SBPCAMRABM_PA00442_7239', 'CAUSALdb_SBPARABM_PA00439_1173',
    'CAUSALdb_SBPCAMR_PA00443_4129', 'CAUSALdb_PPCAMRABM_PA01273_8006',
    # EC2_cap
    'CAUSALdb_IHD_PA01047_12518', 'CAUSALdb_IIIHD_AT623_7454', 'CAUSALdb_IAP_PA01003_12763',
    'CAUSALdb_AP_PA01050_12779', 'CAUSALdb_MI_FG02202_2611', 'CAUSALdb_MI_PA01049_11595',
    'CAUSALdb_MI_GD03524_12724', 'CAUSALdb_IAMI_AT397_3754', 'CAUSALdb_IAMI_PE04817_2332',
    'CAUSALdb_ICIHD_PA01004_12785', 'CAUSALdb_ICIHD_AT400_8702', 'CAUSALdb_OCIHDU_PA01052_12838',
    'CAUSALdb_VHPDBDA_PA00759_6536', 'CAUSALdb_VHPDBDA_MR09598_4365', 'CAUSALdb_CA_PA01051_12798',
    'CAUSALdb_CA_FG02182_12633', 'CAUSALdb_CAD_PH369_11255', 'UKBB_CAD_73',
    'CAUSALdb_CDERE_F900741_12909', 'FinnGen_FG_CVD_385',
    'CAUSALdb_AHBPD_FG01794_6396', 'CAUSALdb_AHBPD_GA174_7131', 'CAUSALdb_AHBPD_MR14447_6861',
    'CAUSALdb_AHBPD_PE04239_873', 'CAUSALdb_IOMHBP_MR28999_551', 'CAUSALdb_IOMHBP_PE01463_12723',
    'CAUSALdb_IOSHBP_FG00392_5673', 'CAUSALdb_IOSHBP_FG03221_9769', 'CAUSALdb_IOSHBP_GA466_3733',
    'CAUSALdb_IOSHBP_MR33330_2470', 'CAUSALdb_IOSHBP_PA00681_12179', 'CAUSALdb_HHD_F901152_3946',
    'FinnGen_I9_HYPTENSHD_610', 'CAUSALdb_DSIIEPH_MR34051_11933', 'CAUSALdb_DBPAR_MR30720_10852',
    'CAUSALdb_AMNTTAOI_F902188_13634',
    'CAUSALdb_TMCA_MR08697_9023', 'CAUSALdb_TMCA_FG00247_1944', 'CAUSALdb_TMCA_FG03526_9552',
    'CAUSALdb_TMCA_GA432_4844', 'CAUSALdb_TMCA_PA00650_5219', 'CAUSALdb_atenolol_PE06857_4498',
    'CAUSALdb_TMCA_PA00654_11203', 'CAUSALdb_TMCA_FG00257_11923', 'CAUSALdb_TMCA_FG03519_8310',
    'CAUSALdb_TMCA_GA435_4643', 'CAUSALdb_TMCA_MR36943_11159', 'CAUSALdb_amlodipine_PE06822_10122',
    'CAUSALdb_TMCR_PE00484_3532', 'CAUSALdb_TMCR_MR19121_6443', 'CAUSALdb_TMCR_FG00241_4268',
    'CAUSALdb_TMCR_FG03491_1228', 'CAUSALdb_ramipril_PE07149_4039',
    'CAUSALdb_bendroflumethiazide_PA01103_3373', 'CAUSALdb_TMCB_MR26448_11446',
    'CAUSALdb_TMCB_GA441_860', 'CAUSALdb_TMCB_FG03461_11749', 'CAUSALdb_TMCB_FG00277_10767',
    'CAUSALdb_TMCB_PA00660_12238', 'CAUSALdb_AIAH_PE06784_3774', 'CAUSALdb_ARBAHA_PE06828_3499',
    'CAUSALdb_CCBDAH_PE06901_12806', 'CAUSALdb_TDD_PE07199_11636', 'CAUSALdb_HFAAM_F901141_7619',
    'FinnGen_I9_HEARTFAIL_AND_ANTIHYPERT_603',
    'CAUSALdb_TMCA_FG00248_8952', 'CAUSALdb_TMCA_FG03313_12648', 'CAUSALdb_TMCA_MR38574_1236',
    'CAUSALdb_TMCA_PE00589_3470', 'CAUSALdb_MFPRCHA_FG02045_406', 'CAUSALdb_MFPRCHA_FG03306_869',
    'CAUSALdb_MFPRCHA_MR30766_10228', 'CAUSALdb_MFPRCHA_PE03621_12258',
    'CAUSALdb_VTD_AT497_7185', 'CAUSALdb_DVTD_AT262_2451', 'CAUSALdb_VT_GCST90038607_12888',
    'CAUSALdb_DOAAACF_F900742_6219', 'FinnGen_FG_DOAAC_386',
    'CAUSALdb_MONV_AT540_10339', 'CAUSALdb_MONV_PE05009_1847', 'CAUSALdb_GCA_PE06083_4441',
    'CAUSALdb_TA_F901804_6515', 'CAUSALdb_EGWPMAP_GD00718_9690', 'CAUSALdb_EGWPMAP_GD09513_11471',
    'CAUSALdb_TMCS_FG00242_7352', 'CAUSALdb_TMCS_PE00504_12140', 'CAUSALdb_MFCBPODCLM_FG02100_10951',
    'CAUSALdb_MFCBPODCLM_FG03197_12683', 'CAUSALdb_MFCBPODCLM_PE03678_10826',
    'CAUSALdb_OHD_F900743_8797', 'CAUSALdb_LVSM_GD01014_9685', 'CAUSALdb_LVSM_GD01012_6749',
    'CAUSALdb_RVSVM_GCST90134594_5914',
    'CAUSALdb_BMIF_PH002_7664', 'CAUSALdb_BMIM_PH003_8598', 'CAUSALdb_BMI_PH001_8012',
    'CAUSALdb_OC_PH199_2515', 'FinnGen_E4_OBESITYNAS_301', 'CAUSALdb_WHRAFBIMYO_PH246_4661',
    'CAUSALdb_CTS_PA00800_12703',
    # EC3_cap
    'FinnGen_Q17_CONGEN_MALFO_PULMONARY_TRICU_VALVES_1155', 'CAUSALdb_CMOPATV_F902128_10748',
    'CAUSALdb_RVEDV_GCST90134588_921', 'CAUSALdb_RVEDVM_GCST90134592_8615',
    # EC4_immune
    'CAUSALdb_MAPAR_PA00965_13518', 'CAUSALdb_MAPAR_PA00968_13250', 'UKBB_MAP_31', 'UKBB_DBP_40',
    'CAUSALdb_MAPCAMR_PA00972_12521', 'CAUSALdb_MAPCAMR_PA00969_13268', 'CAUSALdb_SBPAR_FG01897_12477',
    'CAUSALdb_DBPAR_PA00921_13245', 'CAUSALdb_DBPAR_FG01896_11622', 'UKBB_SBP_21',
    'FinnGen_I9_HYPTENS_609',
    # EC5_art
    'CAUSALdb_aging_GD09084_10255', 'CAUSALdb_IEPH_GA506_11602', 'CAUSALdb_VHPDBDHBP_GA366_13021',
    'FinnGen_I9_MI_STRICT_617', 'CAUSALdb_MFCBPODCLM_GA405_11771', 'CAUSALdb_TMCS_FG03341_10819',
    'CAUSALdb_BMI_PH153_11284',
    # EC6_ven
    'CAUSALdb_DBPCAMR_PA00959_13287', 'CAUSALdb_DBPAR_GA194_12301', 'CAUSALdb_MFCBPODBPM_PE03680_12008',
    'CAUSALdb_MFCBPDOTEHBPM_MR04307_13379', 'CAUSALdb_MFCBPDOTEHBPM_FG02042_13135',
    'CAUSALdb_NCICSRH_GA412_11720', 'CAUSALdb_CAD_CA449_9095', 'FinnGen_FG_OTHHEART_387',
    # EC10_CMC-like
    'CAUSALdb_PEHCPCATP_F901995_3137',
    # FB1
    'CAUSALdb_VEGFDL_GD02058_9654', 'CAUSALdb_MCIIMTAD_PE04155_6439',
    # FB2
    'CAUSALdb_Hypertension_MR11092_1524', 'CAUSALdb_lisinopril_PE07052_8668', 'CAUSALdb_EPT_BE225_3268',
    'CAUSALdb_OPMOKIOCPSN_PE02317_676', 'CAUSALdb_OPMOUIOELR_PE02727_9975',
    # FB3
    'CAUSALdb_LAL_GCST90019513_13769', 'CAUSALdb_DOA_F901112_2791',
    # EC8_ln
    'CAUSALdb_SBPMRABM_PE04525_1102', 'CAUSALdb_LVSM_GD01008_3587', 'CAUSALdb_LVSM_GD01007_5949',
    # B_plasma
    'CAUSALdb_MORA_PE04992_12159', 'CAUSALdb_RA_FG02333_8954', 'FinnGen_M13_SYSTCONNECT_978',
    # NK_CD16hi
    'CAUSALdb_AHA_AT117_12388', 'CAUSALdb_AHOA_GCST90038661_11696', 'CAUSALdb_MSLE_PE05010_11278',
    'CAUSALdb_SLE_PE06507_11676', 'CAUSALdb_MOIS_AT342_5563',
    # NK_CD56hi
    'CAUSALdb_aging_GD09088_6027', 'FinnGen_E4_GRAVES_STRICT_281', 'FinnGen_AUTOIMMUNE_HYPERTHYROIDISM_59',
    # Mast
    'CAUSALdb_PAM_GD00214_8237',
    # Meso
    'CAUSALdb_CIMTMOTMC_GCST90092503_5618', 'CAUSALdb_OPMOLEOCAAPROCA_PE02341_6977',
    # PC1_vent
    'CAUSALdb_VWFAEGAFM_DB182_3881', 'CAUSALdb_MCIIMTAD_PE04158_8333', 'CAUSALdb_MCIIMTAD_PE04149_3358',
    'CAUSALdb_MCIIMTAD_PE04148_4124', 'CAUSALdb_TMCR_GA427_132', 'CAUSALdb_CS_GCST90104541_8396',
    # SMC1_basic
    'CAUSALdb_DBPMRABM_PE04488_5307', 'CAUSALdb_DBPMRABM_PE04487_5416', 'CAUSALdb_DBPMR_FG02169_11270',
    'CAUSALdb_DBPMR_PE04474_10423', 'CAUSALdb_DBPMR_MR16140_5201',
    # CD14+Mo
    'FinnGen_AUTOIMMUNE_58', 'UKBB_DVT_19',
    # CD16+Mo
    'UKBB_AID_Combined_70', 'FinnGen_AUTOIMMUNE_NONTHYROID_60',
    'FinnGen_AUTOIMMUNE_NONTHYROID_STRICT_61', 'CAUSALdb_NCICSRRA_PE00354_11643',
    # DC
    'CAUSALdb_SSSD_F902222_8727', 'CAUSALdb_ONVF_F901969_10908',
    # LYVE1+IGF1+MP
    'CAUSALdb_PRPPL_GD02026_2743', 'CAUSALdb_TTPAL_GD02055_6581', 'CAUSALdb_RA_PA01075_13779',
    'FinnGen_OTHER_SYSTCON_FG_1121', 'FinnGen_Z21_TOBAC_USE_1234', 'CAUSALdb_PNAAC_PE06081_6409',
    # LYVE1+TIMD4+MP
    'CAUSALdb_CRPL_MR12753_12950', 'CAUSALdb_RL_GD02023_5626', 'CAUSALdb_SH_F901150_5479',
    'CAUSALdb_UDWMUC_F900545_1280', 'CAUSALdb_ISLAA_MR39583_311', 'CAUSALdb_PVD_PE06075_7171',
    'CAUSALdb_AOA_PE06066_3174', 'CAUSALdb_ODOAAC_F901116_4879', 'CAUSALdb_CP_GCST90038605_12873',
    'CAUSALdb_RVT_GCST90270399_14511', 'CAUSALdb_IOSHD_GA463_8221', 'CAUSALdb_IOSHD_FG00382_3405',
    'BBJ_RA_63', 'FinnGen_RHEUMA_SEROPOS_WIDE_1182', 'FinnGen_RHEUMA_OTHER_WIDE_1178',
    'FinnGen_SPONDYLOARTHRITIS_1197', 'FinnGen_M13_ANKYLOSPON_STRICT_879', 'FinnGen_M13_ANKYLOSPON_878',
    'FinnGen_M13_SACROILIITIS_961', 'FinnGen_M13_SPONDYLINFLAMNAS_970', 'CAUSALdb_AS_AT141_7981',
    'CAUSALdb_LE_F901544_10938', 'FinnGen_L12_LUPUS_842', 'FinnGen_SLE_FG_1193',
    'CAUSALdb_GDSD_F900566_13765', 'FinnGen_M13_SYSTSLCE_979',
    # Purkinje_cell
    'CAUSALdb_AB_F901118_2717', 'CAUSALdb_CCD_PE06016_3078', 'CAUSALdb_HFN_PE06045_8901',
    'CAUSALdb_IHF_PE04837_9037', 'CAUSALdb_CHFN_PE06043_3496', 'CAUSALdb_NC_F901166_5300',
    'CAUSALdb_IM_PE07035_1061', 'CAUSALdb_TMCCA_PE00836_5385', 'CAUSALdb_TMCLHMMT_PE00537_3962',
    # vCM1
    'CAUSALdb_PT_F901174_8133', 'FinnGen_I9_PAROXTAC_623', 'CAUSALdb_QI_GCST90165290_10872',
    'FinnGen_I9_CONDUCTIO_598', 'CAUSALdb_LDD_PE07058_2753', 'CAUSALdb_furosemide_PE07000_8359',
    'CAUSALdb_TMCCA_PE00831_1337', 'CAUSALdb_TMCD_FG00256_357', 'CAUSALdb_doxazosin_PA01112_3901',
    'FinnGen_I9_HEARTFAIL_EXMORE_607', 'FinnGen_Q17_OTHER_CONGEN_MALFO_HEART_1168',
    # vCM3_stressed
    'CAUSALdb_HN_FG02755_4618', 'CAUSALdb_INAVD_AT222_9384', 'CAUSALdb_OPMOKXROAV_PE02290_3490',
    'CAUSALdb_HVD_PE05976_388', 'CAUSALdb_HVR_PE05981_9076', 'CAUSALdb_CCA_PE06635_4119',
    'CAUSALdb_CACCA_PE06634_1554', 'CAUSALdb_LVEDVAWBAS_GCST90268133_14472',
    'FinnGen_I9_HYPTENSRD_611', 'CAUSALdb_IAMAEGAFAAS_DB076_6102', 'CAUSALdb_DDAEGAFM_DB154_9242',
    'CAUSALdb_DRPADTHC_MR06644_9441',
    # vCM4
    'FinnGen_I9_HEARTFAIL_AND_HYPERTCARDIOM_605', 'FinnGen_I9_CARDMYOOTH_594',
    'FinnGen_FG_CARDMYO_384', 'FinnGen_I9_CARDMYO_592', 'CAUSALdb_LVM_GD00646_5145',
    'CAUSALdb_BS_GCST90086158_7800', 'CAUSALdb_FDAB_PE06018_3790', 'FinnGen_I9_AVBLOCK_589',
    'CAUSALdb_Myocarditis_F901164_3304', 'CAUSALdb_CFVM_GCST90093317_6752',
    'CAUSALdb_CFVM_GCST90093316_2897', 'CAUSALdb_PWRI_FG01901_1681', 'CAUSALdb_PWRI_PA00933_1035',
    'CAUSALdb_PWRI_MR10179_1322', 'CAUSALdb_PWASI_PE04110_2436', 'CAUSALdb_PWASI_BE302_10308',
    'CAUSALdb_PWPTPT_PE04339_9064', 'CAUSALdb_PE_F902039_6718', 'CAUSALdb_candesartan_PE06902_13333',
    'CAUSALdb_TMCCC_FG00273_2697', 'CAUSALdb_TMCCC_FG03798_1906', 'CAUSALdb_TMCCC_MR07127_2968',
    'CAUSALdb_TMCCC_PE00886_2990', 'CAUSALdb_TMCE_FG03876_256', 'CAUSALdb_TMCE_MR39907_2083',
    'CAUSALdb_TMCL_GA426_8650', 'CAUSALdb_SAAAB_PE07163_1421', 'CAUSALdb_BAWHR_GD00428_13718',
    'CAUSALdb_CPODWN_PA00706_6666', 'CAUSALdb_PIPHED_PE06798_9730'
]
trait_info = trait_info[trait_info["f_trait_code"].isin(f_trait_code_list)]
trait_info.to_csv(trait_anno_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")
# trait_info = pd.read_excel(trait_anno_file, sheet_name="result")
trait_info.index = trait_info["f_trait_code"].astype(str)
trait_info.rename_axis("index", inplace=True)

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

cell_type_color_map = {
    'Ventricular Cardiomyocyte': '#bf6161',
    'Atrial Cardiomyocyte': '#bf61b8',
    'Fibroblast': '#6e61bf',
    'Adipocyte': '#61afbf',
    'Myeloid': '#61bf77',
    'Endothelial cell': '#a1bf61',
    'Neural cell': '#bf8761',
    'Lymphatic Endothelial cell': '#bfb161',
    'Mural cell': '#9961bf',
    'Lymphoid': '#6185bf',
    'Mast cell': '#bf89a9',
    'Mesothelial cell': '#89bfa5',
}

cell_type_sort = [
    "Ventricular Cardiomyocyte",
    "Atrial Cardiomyocyte",
    "Endothelial cell",
    "Mural cell",
    "Lymphatic Endothelial cell",
    "Fibroblast",
    "Adipocyte",
    "Mesothelial cell",
    "Neural cell",
    "Myeloid",
    "Lymphoid",
    "Mast cell"
]

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs_with_cell_type_3d.h5ad"))

trait_info["cell_type"] = pd.Categorical(trait_info["cell_type"], categories=cell_type_sort, ordered=True)
trait_info["cell_state"] = trait_info["cell_state"].astype(str)
trait_info.sort_values(['cell_type', 'cell_state'], inplace=True)
trait_info["cell_type__cell_state"] = trait_info["cell_type"].astype(str) + "__" + trait_info["cell_state"].astype(str)

trs_filter = add_trs_anno(trs)
trs_filter.var = trs_filter.var[
    ['id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold', 'f_trait_id',
     'f_trait_index', 'f_trait_code', 'f_trait_abbr', 'f_trait_name', 'f_trait',
     'f_type', 'f_icd10', 'f_category', 'f_sub_category', 'f_three_category', 'f_source_id',
     'f_source_name', 'f_source_genome', 'f_variant_count', 'f_variant_pp_sum', 'f_hg38_count', 'f_hg38_pp_sum',
     'f_cohort', 'f_author', 'f_popu', 'f_sample_size', 'cell_type', 'rank_index', 'cell_state']
]
sciv.fl.save_h5ad(trs_filter, os.path.join(data_path, "trs_use_result.h5ad"))
# trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.layers["trs"] = trs_filter.X

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

trait_top = (
    trait_info
    .sort_values('rank_index')
    .groupby('cell_type', group_keys=False)
    .head(3)
)[["f_trait", "cell_type", "cell_state"]]

categories = cell_anno["cell_type__cell_state"].unique()

def generate_distinct_colors(base_colors, categories_):
    color_dict_ = {}
    l_min, l_max = 0.25, 0.85
    for cell_type, base_hex in base_colors.items():
        cell_type_cells = sorted(
            [c for c in categories_ if c.startswith(cell_type + '__')],
            key=lambda x: x.split('__')[1]
        )
        n = len(cell_type_cells)
        if n == 0:
            continue
        rgb = mcolors.to_rgb(base_hex)
        _, l_base, _ = colorsys.rgb_to_hls(*rgb)
        l_base = max(l_min, min(l_max, l_base))
        l_first = min(l_max, l_base + 0.05)
        for i, cc in enumerate(cell_type_cells):
            if n == 1:
                new_l = l_first
            else:
                new_l = l_first + (i / (n - 1)) * (l_max - l_first)
            rgb = mcolors.to_rgb(base_hex)
            h, _, s = colorsys.rgb_to_hls(*rgb)
            h_shift = (i / max(n, 1)) * 0.1
            new_h = (h + h_shift) % 1.0
            new_s = s * (0.5 + 0.1 * (i / max(n, 1)))
            color_dict_[cc.split('__')[1]] = colorsys.hls_to_rgb(new_h, new_l, new_s)
    return color_dict_

cell_type_base_colors = {
    'Ventricular Cardiomyocyte':  '#e31919', # (心室肌)
    'Atrial Cardiomyocyte':       '#e319d5', # (心房肌)
    'Fibroblast':                 '#3419e3', # (成纤维细胞)
    'Adipocyte':                  '#19c1e3', # (脂肪)
    'Myeloid':                    '#19e348', # (髓系)
    'Endothelial cell':           '#a3e319', # (内皮)
    'Neural cell':                '#e36a19', # (神经)
    'Lymphatic Endothelial cell': '#e3c519', # (淋巴内皮)
    'Mural cell':                 '#9219e3', # (壁细胞)
    'Lymphoid':                   '#1966e3', # (淋巴)
    'Mast cell':                  '#820e54', # (肥大细胞)
    'Mesothelial cell':           '#0e824a'  # (间皮)
}

color_dict = generate_distinct_colors(cell_type_base_colors, categories)

trs_filter = trs_filter[cell_anno.index].copy()

df: DataFrame = trs_filter.T.to_df()
col_anno: DataFrame = trs_filter.obs.copy()

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)

plt.subplots(figsize=(3, 4))
col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_color_map
    ),
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_color_map,
        legend=False,
        text_kws={'fontsize': 8},
        height=1.5
    ),
    CellState=anno_simple(
        col_anno["cell_state"],
        colors=color_dict,
        legend=True,
        height=1.5
    ),
    axis=1,
    verbose=0,
    label_side='right',
    label_kws=dict(color="black", rotation=0, horizontalalignment="left", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_top.index else None, axis=1)
df_rows.name = "Selected"

row_ha_right = HeatmapAnnotation(
    Score=None,
    selected=anno_label(
        df_rows,
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0, 0.5),
        height=2.5,
        **dict(fontsize=6)
    ),
    axis=0,
    verbose=0
)
ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    right_annotation=row_ha_right,
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    rasterized=True,
    antialiased=False,
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)
plt.savefig(f"{_output_}/heatmap_trs_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

trait_list: list = [
    'LV mass, Aung N. et al',
    'LVED mass, Schmidt AF. et al',
    'LVSF measurement, Aung N. et al',
    'LVEF measurement, Aung N. et al',
    'HF & HCM, Kurki, M.I. et al',
    'HBP_FG02030, Longda Jiang. et al',
    'HBP_FG03158, Longda Jiang. et al',
    'HBP_GA366, CTGLAB. et al',
    'HBP_MR41561, Ben Elsworth. et al',
    "ACE inhibitor, Pan-UKB team",
    "ARB, Pan-UKB team",
    "Ramipril_FG00241, Longda Jiang. et al",
    "Ramipril_FG03491, Longda Jiang. et al",
    "Ramipril_MR19121, Ben Elsworth. et al",
    "Ramipril_PE00484, Pan-UKB team",
    "Ramipril_PE07149, Pan-UKB team"
]

trs_filter.var.index = trs_filter.var["f_trait_abbr"].astype(str) + ", " + trs_filter.var["f_author"].astype(str)

trs_use = trs_filter[cell_anno.index, trait_list].copy()

trs_cell_type_use = trs_use[trs_use.obs[
    trs_use.obs["cell_type"].isin(["Ventricular Cardiomyocyte", "Atrial Cardiomyocyte", "Endothelial cell", "Lymphatic Endothelial cell"])
].index].copy()

# 将 "Other heart disease" 替换为 "HF & HCM"
trs_cell_type_use.var["f_trait_label"] = trs_cell_type_use.var["f_trait_label"].replace("Other heart disease", "HF & HCM")

# DataFrame
df: DataFrame = trs_cell_type_use.T.to_df()
col_anno: DataFrame = trs_cell_type_use.obs.copy()

plt.subplots(figsize=(2.5, 2.5))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_color_map
    ),
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_color_map,
        legend=False,
        text_kws={'fontsize': 8},
        height=1.5
    ),
    CellState=anno_simple(
        col_anno["cell_state"],
        colors=color_dict,
        legend=True,
        height=1.5
    ),
    axis=1,
    verbose=0,
    label_side='right',
    label_kws=dict(color="black", rotation=0, horizontalalignment="left", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_list else None, axis=1)
df_rows.name = "Selected"

trs_cell_type_use.var["f_trait_type"] = trs_cell_type_use.var["f_trait_type"].astype(str)
trs_cell_type_use.var["f_trait_label"] = trs_cell_type_use.var["f_trait_label"].astype(str)

row_ha_left = HeatmapAnnotation(
    TraitType=anno_simple(
        trs_cell_type_use.var["f_trait_type"],
        cmap="Set2",
        height=1.5
    ),
    TraitLabel=anno_simple(
        trs_cell_type_use.var["f_trait_label"],
        cmap="tab10",
        height=1.5
    ),
    axis=0,
    verbose=0
)

row_ha_right = HeatmapAnnotation(
    Score=None,
    selected=anno_label(
        df_rows,
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0, 0.5),
        height=2.5,
        **dict(fontsize=6)
    ),
    axis=0,
    verbose=0
)

ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    right_annotation=row_ha_right,
    left_annotation=row_ha_left,
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    rasterized=True,
    antialiased=False,
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.savefig(f"{_output_}/heatmap_trs_cell_use.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

trait_anno = trs_filter.var.copy()
trs_filter.var = trs_filter.var[["id", "f_trait_id", "f_trait_code"]]

trait_output: str = f"{plot_output}/trait"

trs_diff_cell_state_adata = sciv.pp.adata_group(trs_filter, "cell_state", "cell_type", axis=1, method="mean")

for _trait_id_ in trait_list:
    df = sciv.pp.adata_map_df(trs_diff_cell_state_adata[:, _trait_id_], "value")
    _output_ = f"{trait_output}/violin_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="cell_type",
        palette=cell_type_color_map,
        legend=False,
        line_width=0.2,
        marker_size=1.5,
        strip_alpha=0.6,
        strip_line_width=0.2,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        rasterized=True,
        antialiased=False,
        title=_trait_id_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_violin_{_trait_id_}.pdf"
    )
    _output_ = f"{trait_output}/manhattan_cell_state"
    file.makedirs(_output_)
    df["cell_type"] = pd.Categorical(df["cell_type"], categories=cell_type_color_map.keys(), ordered=True)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    ax = sciv.pl.manhattan(
        df=df,
        y="value",
        groupby="cell_type",
        label="cell_state",
        colors=list(cell_type_color_map.values()),
        y_limit=(0, df["value"].values.max() + 0.1),
        size=5,
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
    sciv.ul.plot_end(title=_trait_id_, x_name="Cell state", y_name="Mean TRS", output=f"{_output_}/trs_cell_type_manhattan_{_trait_id_}.pdf")

for _trait_id_ in trait_list:
    df = sciv.pp.adata_map_df(trs_filter[:, _trait_id_], "value")
    _output_ = f"{trait_output}/violin_cell"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="cell_type",
        palette=cell_type_color_map,
        legend=False,
        line_width=0.1,
        marker_size=0.3,
        strip_alpha=0.2,
        strip_line_width=0,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        rasterized=True,
        antialiased=False,
        title=_trait_id_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_violin_{_trait_id_}.pdf"
    )
    _trait_cell_type_ = trait_anno[trait_anno.index == _trait_id_]["cell_type"].values[0]
    df_cell_type = df[df["cell_type"] == _trait_cell_type_]
    df_cell_type["cell_state"] = df_cell_type["cell_state"].astype(str)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5 if _trait_cell_type_ == "Endothelial cell" else 2, 1.5))
    ax = sciv.pl.violin_significance(
        df=df_cell_type,
        value="value",
        groupby="cell_state",
        legend=False,
        palette="Set2",
        line_width=0.1,
        marker_size=0.3,
        strip_alpha=0.2,
        strip_line_width=0,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        rasterized=True,
        antialiased=False,
        title=_trait_id_ + " " + _trait_cell_type_,
        x_name="Cell state",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_state_violin_{_trait_id_}.pdf"
    )


example_trait_list: list = [
    "HF & HCM, Kurki, M.I. et al",
    "Ramipril_FG03491, Longda Jiang. et al"
]

archr_path: str = f"{base_path}/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
tf_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_tf_activity_matrix_archr.h5ad")
gene_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_gene_activity_matrix_archr.h5ad")

tf_activity.var["tf_name"] = tf_activity.var["name"].str.split("_", expand=True)[0].astype(str)
tf_activity.var.index = tf_activity.var["tf_name"].astype(str)
tf_activity.var.rename_axis("index", inplace=True)

_output_ = f"{plot_output}/element"
file.makedirs(_output_)

_trait_ = "Ramipril_FG03491, Longda Jiang. et al"
sciv.ul.log().info(f"Start {_trait_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 83

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['SOX9', 'SOX4', 'SOX13', 'SOX12', 'SOX5', 'SOX6', 'SOX30', 'SOX11', 'SOX15', 'SOX7', 'HOXB1', 'ASCL1', 'NEUROD6',
 'NEUROD4', 'NEUROG3', 'MSC', 'ASCL2', 'NHLH2', 'TFAP4', 'MAFA']
>>> 
"""

ramipril_tf_data = pd.read_table(f"{data_path}/variant/ramipril_tf_enrichment.txt")

"""
>>> ramipril_tf_data["name"].unique().size
451
>>> 
"""

ramipril_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(ramipril_tf_data["name"].values))
ramipril_inter_tf.sort()
print(ramipril_inter_tf)

"""
>>> len(ramipril_inter_tf)
37
>>> ramipril_inter_tf
['BARX1', 'BARX2', 'CTCF', 'FOXA3', 'FOXD1', 'FOXE3', 'FOXF1', 'FOXI2', 'FOXJ2', 'FOXM1', 'FOXN3', 'FOXO1', 'FOXO3',
 'FOXP1', 'FOXP2', 'FOXP4', 'FOXQ1', 'KLF1', 'LEF1', 'MEOX2', 'NHLH2', 'ONECUT3', 'SOX11', 'SOX13', 'SOX15', 'SOX17',
 'SOX2', 'SOX21', 'SOX3', 'SOX30', 'SOX4', 'SOX5', 'SOX6', 'SOX7', 'SOX9', 'SRY', 'TFAP4']
"""

sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Pearson correlation",
    text_labels=ramipril_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_} across cells",
    x_name="TF",
    y_name="Pearson correlation",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_tf_trs_pearson_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=ramipril_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    cmap="coolwarm",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_cell_tf_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=ramipril_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 497

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_selected_list
['SOX18', 'SOX17', 'TCEA2', 'BTNL9', 'RP1L1', 'SLCO2A1', 'LINC01565', 'MIR8089', 'SHANK3', 'CX3CL1', 'ZNF703',
 'TMEM72-AS1', 'LINC01271', 'PRKAG2-AS1', 'CEBPB-AS1', 'ATP6V1E2', 'CCND2-AS1', 'CEBPB', 'NKD1', 'ZEB2']
>>> 
"""

ramipril_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_12398", "hg38")

"""
>>> ramipril_magma_data["gene"].values
array(['ARHGAP42', 'ATXN2', 'CDKN2B-AS1', 'CEP70', 'CSK', 'CUBN',
       'CYP1A2', 'ENSG00000264545', 'ENSG00000269570', 'ENSG00000280010',
       'ESYT3', 'FAIM', 'FES', 'FURIN', 'GLYAT', 'KCNA2', 'KCNK3',
       'LINC02356', 'LPA', 'LPXN', 'MIR4513', 'MRAS', 'NOS3', 'OR5B12',
       'OR5B2', 'PREP', 'RGL3', 'SH2B3', 'ZFP91', 'ZFP91-CNTF'],
      dtype=object)
>>> ramipril_magma_data["gene"].values.size
30
>>> 
"""

ramipril_inter_gene = set(gene_selected_data["name"].values).intersection(ramipril_magma_data["gene"].values)
print(ramipril_inter_gene)

"""
>>> ramipril_inter_gene
{'KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'}
"""

gene_selected_list.extend(['KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_gene_trs_pearson_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_cell_gene_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=gene_selected_data["name"].values,
    set2=ramipril_magma_data["gene"].values,
    name1="Gene with high similarity",
    name2="Gene with enriched the trait",
    output=f"{_output_}/{_trait_}_gene_venn.pdf"
)


ramipril_gene_variant_map_data = sciv.tl.list_magma_variant_info_data_by_trait_id("trait_id_12398", "hg38")

ramipril_g2v_map = ramipril_gene_variant_map_data[ramipril_gene_variant_map_data["gene"].isin(ramipril_inter_gene)]
ramipril_t2v_map = ramipril_tf_data[ramipril_tf_data["name"].isin(ramipril_inter_tf)]

ramipril_g2v_overlap_map = ramipril_g2v_map[ramipril_g2v_map["rsId"].isin(ramipril_t2v_map["rsId"])]
ramipril_t2v_overlap_map = ramipril_t2v_map[ramipril_t2v_map["rsId"].isin(ramipril_g2v_map["rsId"])]














_trait_ = "HF & HCM, Kurki, M.I. et al"
sciv.ul.log().info(f"Start {_trait_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 339

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['PTF1A', 'TCF12', 'REST', 'TFAP2B', 'TP73', 'PPARA', 'MYF5', 'NR5A2', 'ZNF423', 'ZKSCAN1', 'KDM2B', 'EGR2', 'E2F4',
 'EGR3', 'CENPB', 'E2F5', 'E2F1', 'SPDEF', 'GMEB1', 'MYBL1']
>>> 
"""

hf_hcm_tf_data = pd.read_table(f"{data_path}/variant/hf_hcm_tf_enrichment.txt")

"""
>>> hf_hcm_tf_data["name"].unique().size
167
>>> 
"""

hf_hcm_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(hf_hcm_tf_data["name"].values))
hf_hcm_inter_tf.sort()
print(hf_hcm_inter_tf)

"""
>>> hf_hcm_inter_tf
['ARID3C', 'ATF1', 'BATF', 'CDX1', 'CDX2', 'CIC', 'CPEB1', 'CREM', 'CTCFL', 'DLX1', 'DLX2', 'DLX5', 'DNMT1', 'EHF',
 'ELF4', 'FIGLA', 'FOS', 'FOSL2', 'FOXC2', 'FOXJ1', 'FOXL1', 'FOXO6', 'GFI1', 'GFI1B', 'HDX', 'HOXA9', 'KLF10', 'KLF11',
 'KLF13', 'KLF14', 'KLF16', 'KLF4', 'KLF5', 'KLF6', 'KLF7', 'KLF8', 'KLF9', 'MEF2C', 'MEF2D', 'MYF5', 'MYOG', 'NFAT5',
 'NFATC4', 'NFE2', 'NFIC', 'NR1H2', 'NR3C1', 'OTX1', 'PGR', 'RARB', 'SMAD5', 'SMAD9', 'SOX11', 'SP7', 'SP8', 'SPDEF',
 'SPIC', 'SRF', 'STAT3', 'STAT5B', 'TCF21', 'TCF7', 'TEAD3', 'WT1', 'ZIC2', 'ZNF219', 'ZNF263', 'ZNF281', 'ZNF333',
 'ZNF35', 'ZNF524', 'ZSCAN16']
>>> len(hf_hcm_inter_tf)
72
"""

sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Pearson correlation",
    text_labels=hf_hcm_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_} across cells",
    x_name="TF",
    y_name="Pearson correlation",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_tf_trs_pearson_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=hf_hcm_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_cell_tf_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=hf_hcm_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 828

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_selected_list
['MIR208B', 'MYH7', 'MYL2', 'TDGF1', 'NRN1L', 'NGDN', 'LINC01405', 'LRRC2-AS1', 'LRRC2', 'C11orf21', 'AKT3', 'RTN4',
 'EEF1A1', 'VIM', 'PLXND1', 'EVL', 'LINC01714', 'HIST1H2BK', 'GSG1', 'TNFRSF1A']
>>> 
"""

hf_hcm_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_15088", "hg38")

"""
>>> hf_hcm_magma_data["gene"].values
array(['AHNAK', 'AMBRA1', 'ARHGAP1', 'ATG13', 'CREB3L1', 'CSTPP1', 'DGKZ',
       'ENSG00000254447', 'ENSG00000255041', 'ENSG00000255230',
       'ENSG00000255240', 'ENSG00000255314', 'ENSG00000285658', 'EVA1CP4',
       'GLYAT', 'GLYATL1', 'HNRNPUL2', 'HNRNPUL2-BSCL2', 'LINC02489',
       'LINC02687', 'MS4A4A', 'PATL1', 'PPP2R5B', 'PTPRJ', 'RNU2-2P',
       'SLC15A3', 'SLC43A1', 'SMTNL1', 'UBE2L6', 'UNC93B1', 'WDR74'],
      dtype=object)
>>> hf_hcm_magma_data["gene"].values.size
31
>>> 
"""

ramipril_inter_gene = set(gene_selected_data["name"].values).intersection(hf_hcm_magma_data["gene"].values)
print(ramipril_inter_gene)

"""
>>> ramipril_inter_gene
{'ARHGAP1', 'UBE2L6'}
"""

gene_selected_list.extend(['ARHGAP1', 'UBE2L6'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_gene_trs_pearson_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_}_cell_gene_activity_pearson_heatmap.pdf"
)
