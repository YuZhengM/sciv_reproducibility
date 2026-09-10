以下是按每个 tissue × cell_type 组合，兼顾 rank_index 排序（取最小值优先）找到的对应性状（每个组合一个）：

| f_trait_code                           | f_trait                                                       | tissue    | cell_type                           |
|----------------------------------------|---------------------------------------------------------------|-----------|-------------------------------------|
| FinnGen_CD2_BENIGN_ADRENAL_123         | Benign neoplasm: Adrenal gland                                | adrenal   | Adrenocortical cells                |
| FinnGen_E4_CUSHING_264                 | Cushing syndrome                                              | adrenal   | Vascular endothelial cells          |
| CAUSALdb_SFN_FG00356_5812              | Suffer from 'nerves'                                          | cerebrum  | Excitatory neurons                  |
| CAUSALdb_COBANS_PE05561_2966           | Cancer of brain and nervous system                            | cerebrum  | Astrocytes                          |
| CAUSALdb_MCP_GD00546_11628             | multisite chronic pain                                        | cerebrum  | Inhibitory neurons                  |
| CAUSALdb_LS_GD09655_4977               | Lacunar stroke                                                | cerebrum  | SKOR2_NPSR1 positive cells          |
| FinnGen_H7_GLAUCOMA_NTG_488            | Normotensive glaucoma                                         | eye       | Photoreceptor cells                 |
| FinnGen_H7_LAGOPHTALMOS_505            | Lagophthalmos                                                 | eye       | Horizontal cells/Amacrine cells     |
| CAUSALdb_RARC_F901012_1304             | Retinoschisis and retinal cysts                               | eye       | Retinal progenitors and Muller glia |
| CAUSALdb_AF_CA249_11399                | Atrial fibrillation                                           | heart     | Cardiomyocytes                      |
| CAUSALdb_LLE_PE04987_2972              | L93 Lupus erythematosus                                       | heart     | Smooth muscle cells                 |
| CAUSALdb_HFACHD_F901142_3402           | Heart failure and coronary heart disease                      | heart     | Stromal cells                       |
| CAUSALdb_DSIIEPH_MR34051_11933         | I10 Essential (primary) hypertension                          | heart     | Vascular endothelial cells          |
| FinnGen_K11_PARALIL_780                | Paralytic ileus                                               | intestine | Intestinal epithelial cells         |
| CAUSALdb_AC_PE06233_8476               | Appendiceal conditions                                        | intestine | Intestine_Unknown.8                 |
| FinnGen_K11_IBD_STRICT_752             | Inflammatory bowel disease, strict                            | intestine | Myeloid cells                       |
| FinnGen_N14_DIALYSIS_1009              | Dialysis                                                      | kidney    | Metanephric cells                   |
| CAUSALdb_DSIZPHOMNOUT_MR15276_12860    | Z85.5 Personal history of malignant neoplasm of urinary tract | kidney    | Ureteric bud cells                  |
| CAUSALdb_CKD_GD00545_12458             | chronic kidney disease                                        | kidney    | Mesangial cells                     |
| CAUSALdb_KODOBT_PE04955_7146           | K83 Other diseases of biliary tract                           | liver     | Hepatoblasts                        |
| CAUSALdb_MDCE_F901832_11689            | Myeloproliferative diseases (CML excluded)                    | liver     | Erythroblasts                       |
| CAUSALdb_OWON_PE06735_3876             | Open wound of neck                                            | lung      | Stromal cells                       |
| CAUSALdb_MS_AT343_7340                 | M47 Spondylosis                                               | muscle    | Skeletal muscle cells               |
| CAUSALdb_PLDD_F901991_8922             | Perineal laceration during delivery                           | muscle    | Satellite cells                     |
| CAUSALdb_CP_FG02678_2173               | Chronic pancreatitis                                          | pancreas  | Acinar cells                        |
| CAUSALdb_OOMDCEBCPCATP_AT579_569       | O99 Other maternal diseases complicating pregnancy            | placenta  | Trophoblast giant cells             |
| FinnGen_O15_PREG_OTHER_MAT_DISORD_1110 | Other maternal disorders predominantly related to pregnancy   | placenta  | Extravillous trophoblasts           |
| FinnGen_O15_ANTEPART_HAEM_NAS_1076     | Antepartum haemorrhage                                        | placenta  | IGFBP1_DKK1 positive cells          |
| CAUSALdb_NL_F901160_2859               | Nonspecific lymphadenitis                                     | spleen    | Vascular endothelial cells          |
| CAUSALdb_MNOSCEAC_F900214_6066         | Malignant neoplasm of stomach                                 | stomach   | Goblet cells                        |
| CAUSALdb_HLCEAC_F900355_5640           | Hodgkin lymphoma                                              | thymus    | Antigen presenting cells            |
| BBJ_GD_30                              | Graves' disease                                               | thymus    | Thymocytes                          |

说明：每个 tissue + cell_type 组合仅保留 rank_index 最小（相关性排序最靠前）的一条性状，即该细胞类型最优先关联的疾病性状。
