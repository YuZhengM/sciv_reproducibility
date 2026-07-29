# -*- coding: UTF-8 -*-


import pandas as pd

if __name__ == '__main__':
    traits = [
        "CAUSALdb_UTIKI_AT108_519",
        "CAUSALdb_TOCIDICIS_MR35410_3643",
        "FinnGen_N14_RENFAIL_1058",
        "CAUSALdb_BC_AT546_7929",
        "CAUSALdb_COB_FG02586_3229",
        "FinnGen_CD2_INSITU_SKIN_EXALLC_188",
        "CAUSALdb_COBANS_PE05561_2966",
        "FinnGen_N14_PYELONEPHR_1055",
        "CAUSALdb_LA_GCST004744_11179",
        "FinnGen_C3_SQUOMOUS_CELL_CARCINOMA_SKIN_EXALLC_112",
        "BBJ_Urolithiasis_76",
        "CAUSALdb_LSCDTCETNR_AT278_3943",
        "FinnGen_C3_COLON_EXALLC_76",
        "CAUSALdb_DSIZPHOMNOUT_MR15276_12860",
        "FinnGen_C3_COLON_ADENO_EXALLC_75",
        "CAUSALdb_CSSNS_GD00218_3016",
        "CAUSALdb_MAUNOBANS_PE05560_2314",
        "CAUSALdb_CC_GCST012876_12171",
        "CAUSALdb_TOCICUOQOB_MR07804_952",
        "CAUSALdb_CCSRSC_PE00154_12715",
        "CAUSALdb_NPG_PE06315_8813",
        "CAUSALdb_NNS_PE05045_6200"
    ]

    data = pd.read_excel(r"H:\keti\topic\result\TCGA\data_use\difference\trait_info_filtered_calibration.xlsx")
    data = data[data["f_trait_code"].isin(traits)]
    data.index = data["f_trait_code"].astype(str)
    data = data[["f_trait", "f_author"]]

    trait_abbr_map = {
        "Diagnoses - secondary ICD10: Z85.5 Personal history of malignant neoplasm of urinary tract": "Malignant neoplasm of UT",
        "urinary tract infection/kidney infection": "UTI/KI",
        "breast cysts": "Breast cysts",
        "Type of cancer: ICD10: C50.4 Upper-outer quadrant of breast": "Breast (UOQ)",
        "Type of cancer: ICD10: D05.1 Intraductal carcinoma in situ": "ICIS",
        "Colorectal cancer": "Colorectal cancer",
        "Malignant neoplasm of colon (controls excluding all cancers)": "Colon cancer",
        "Colon adenocarcinoma (controls excluding all cancers)": "COAD",
        "Cancer of brain": "Brain cancer",
        "Cancer of brain and nervous system": "BNS Cancer",
        "Manlignant and unknown neoplasms of brain and nervous system": "BNS malignant & Unknown neoplasms",
        "N04 Nephrotic syndrome": "Nephrotic syndrome",
        "Acute tubulo-interstitial nephritis": "ATIN",
        "Non-proliferative glomerulonephritis": "Non-proliferative GN",
        "Childhood steroid-sensitive nephrotic syndrome": "Childhood SSNS",
        "Renal failure": "Renal failure",
        "Urolithiasis": "Urolithiasis",
        "Lung adenocarcinoma": "LUAD",
        "Carcinoma in situ of skin (controls excluding all cancers)": "Carcinoma in situ of skin",
        "Squamous cell neoplasms and carcinomas of the skin (controls excluding all cancers)": "Skin SCC",
        "Cancer code, self-reported: skin cancer": "Skin cancer",
        "L57 Skin changes due to chronic exposure to nonionising radiation": "Skin changes (CENR)"
    }

    data["trait_abbr"] = data["f_trait"].map(trait_abbr_map) + ", " + data["f_author"]

    print(data[data.index.isin([
        'CAUSALdb_LA_GCST004744_11179', 'CAUSALdb_LSCDTCETNR_AT278_3943',
        'CAUSALdb_NPG_PE06315_8813', 'FinnGen_C3_COLON_ADENO_EXALLC_75'
    ])])
