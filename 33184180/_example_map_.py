# -*- coding: UTF-8 -*-

import pandas as pd

if __name__ == '__main__':
    traits = [
        "CAUSALdb_OOMDCEBCPCATP_AT579_569",
        "CAUSALdb_BNC_F900246_2103",
        "FinnGen_H7_GLAUCOMA_NTG_488",
        "CAUSALdb_SFN_FG00356_5812",
        "FinnGen_M13_ILIOTIBBAND_928",
        "CAUSALdb_GAD_F900679_8583",
        "CAUSALdb_KC_BE112_2308",
        "CAUSALdb_ODOP_F901415_7488",
        "CAUSALdb_CPCOCN_PE03711_12821",
        "CAUSALdb_IDDWM_PE06566_5008",
        "FinnGen_Z21_KIDNEY_TRANSPLANT_STATUS_1230",
        "FinnGen_E4_LACTONAS_292",
        "FinnGen_N14_DIALYSIS_1009",
        "CAUSALdb_OOOOCNEC_AT012_9815",
        "CAUSALdb_PP_F901258_663",
        "CAUSALdb_AF_CA249_11399",
        "FinnGen_K11_PARALIL_780",
        "CAUSALdb_ONR_PE05886_4117",
        "CAUSALdb_HLCEAC_F900355_5640",
        "CAUSALdb_KAS_FG02749_1096",
        "BBJ_GD_30",
        "CAUSALdb_CP_FG02678_2173",
        "FinnGen_CD2_BENIGN_ADRENAL_123",
        "CAUSALdb_BNAG_F900227_6106",
        "FinnGen_I9_AVBLOCK_589"
    ]

    data = pd.read_excel(r"H:\keti\topic\result\33184180\data_use\difference\trait_info_filtered_calibration.xlsx")
    data = data[data["f_trait_code"].isin(traits)]
    data.index = data["f_trait_code"].astype(str)
    data = data[["f_trait", "f_author"]]

    print(data["f_trait"].values.tolist())

    trait_abbr_map = {
        # "Benign neoplasm: Adrenal gland": "Adrenal Benign Neo",
        "Benign neoplasm: Adrenal gland": "Adrenal Benign Neo",
        "Generalized anxiety disorder": "GAD",
        "Suffer from 'nerves'": "Nerves",
        "Other nondiabetic retinopathy": "Non-DM Retinopathy",
        "Normotensive glaucoma": "Normotensive glaucoma",
        "Atrial fibrillation": "AFib",
        "AV-block": "AV-block",
        "Paralytic ileus": "Paralytic ileus",
        "Benign neoplasm: Caecum": "Caecum Benign Neo",
        "Lactose intolerance, other/unspecified": "Lactose intolerance",
        "Kidney transplant status": "Kidney Tx Status",
        "Dialysis": "Dialysis",
        "COVID-19 positive (controls only COVID-19 negative)": "COVID-19 positive",
        "K81 Cholecystitis": "Cholecystitis",
        "Kyphoscoliosis and scoliosis": "Kyphoscoliosis",
        "Pleural plaque": "Pleural Plaque",
        "Intervertebral disc disorder with myelopathy": "IDD w/ Myelopathy",
        "Iliotibial band syndrome": "ITBS",
        "Chronic pancreatitis": "Chronic Pancreatitis",
        "Other diseases of pancreas": "Other Pancreas Dis.",
        "O99 Other maternal diseases classifiable elsewhere but complicating pregnancy, childbirth and the puerperium": "Maternal Dis. Preg.",
        "O94-O99 Other obstetric conditions, not elsewhere classified": "Other Obstetric Cond.",
        "Hodgkin lymphoma (controls excluding all cancers)": "Hodgkin lymphoma",
        "Graves' disease": "Graves' disease"
    }

    data["trait_abbr"] = data["f_trait"].map(trait_abbr_map) + ", " + data["f_author"]

    print(data[data.index.isin([
        'CAUSALdb_BNAG_F900227_6106', 'CAUSALdb_CP_FG02678_2173', 'FinnGen_E4_LACTONAS_292'
    ])])
