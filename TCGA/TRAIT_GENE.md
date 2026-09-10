# 为每个 trait 挑选 top 和 tail 各一个代表性基因
思路：优先从每个基因列表中挑选**有明确癌症/性状相关文献支持的基因**，其次取列表首位。下面给出两种方案。
## 方案一：基于已知癌症相关基因白名单匹配
```python
import pandas as pd
# 性状对应的癌症类型与已知相关基因（可自行扩充/替换为 COSMIC Cancer Gene Census 列表）
cancer_gene_whitelist = {
    "CAUSALdb_UTIKI_AT108_519":        # 尿路/肾感染 (BLCA)
        ["KRT20", "KRT12", "UPK2", "HNF1B", "CDH17", "MMP7", "KLF1", "AURKA", "BARD1", "FGFR2", "IKZF3"],
    "CAUSALdb_CRTOCICMNOB_GA474_5596": # 乳腺癌 (BRCA)
        ["BRCA1", "BRCA2", "AR", "KDM6A", "TP53", "PALB2", "ESR1", "AGR3", "SCGB2A2", "TARP", "STEAP2", "FOXC1", "CDKN2A", "ERBB2"],
    "FinnGen_C3_COLON_ADENO_EXALLC_75":# 结肠腺癌 (COAD)
        ["MYC", "APC", "KRAS", "TP53", "AXIN2", "MUTYH", "CDH17", "CEACAM5", "LGR5", "CD24", "TOP2A", "RRM2", "REG4", "VIL1", "FAP"],
    "CAUSALdb_COB_FG02586_3229":       # 脑癌 (GBMx)
        ["PTEN", "TP53", "EGFR", "NF1", "IDH1", "CDK4", "MDM2", "RB1", "PDGFRA", "BARD1", "NRAS"],
    "CAUSALdb_NPG_PE06315_8813":       # 肾小球肾炎 (KIRC 背景可关注肾脏基因)
        ["PKD1", "PKD2", "NPHS1", "NPHS2", "WT1", "LAMB2", "PROM1", "VAV2", "UMOD", "PTPRO", "ITGB4", "RUNX3", "PAX2"],
    "CAUSALdb_LA_GCST004744_11179":    # 肺腺癌 (LUAD)
        ["EGFR", "ALK", "EML4", "TP53", "STK11", "KEAP1", "MET", "ROS1", "BRAF", "KRAS", "RBM10", "EML4", "NFE2L2", "CDKN2A", "RBM20"],
    "CAUSALdb_MISCEAC_F900364_1489":   # 黑色素瘤 (SKCM)
        ["BRAF", "NRAS", "NF1", "KIT", "CDKN2A", "MITF", "BAP1", "TERT", "PTPN1", "CTNNB1", "DROSHA", "SLC45A2", "MLLT10", "RAC1", "TP53"],
    "BBJ_Urolithiasis_76":             # 尿石症 (KIRP 背景可关注肾脏/尿路基因)
        ["SLC17A1", "SLC17A3", "SLC22A6", "UMOD", "CASR", "VDR", "ALPL", "ANK1", "WNT5A", "TPH1", "ABCG2", "FLT4", "AKT2"],
}
def pick_one(gene_list, whitelist_rank, fallback="first"):
    """优先返回白名单中的基因（按白名单顺序），否则返回列表第一个"""
    gene_set = set(gene_list)
    for g in whitelist_rank:
        if g in gene_set:
            return g, "whitelist"
    return (gene_list[0] if gene_list else None), fallback
# 假设 trait_gene_diff_dict 已存在
# 映射 code -> cancer_type，用于展示
code_to_cancer = {
    "CAUSALdb_UTIKI_AT108_519": "BLCA",
    "CAUSALdb_CRTOCICMNOB_GA474_5596": "BRCA",
    "FinnGen_C3_COLON_ADENO_EXALLC_75": "COAD",
    "CAUSALdb_COB_FG02586_3229": "GBMx",
    "CAUSALdb_NPG_PE06315_8813": "KIRC",
    "CAUSALdb_LA_GCST004744_11179": "LUAD",
    "CAUSALdb_MISCEAC_F900364_1489": "SKCM",
    "BBJ_Urolithiasis_76": "KIRP",
}
results = []
for trait_code, gene_info in trait_gene_diff_dict.items():
    cancer = code_to_cancer.get(trait_code, "?")
    wl = cancer_gene_whitelist.get(trait_code, [])
    top_gene, top_src = pick_one(gene_info["top"], wl)
    tail_gene, tail_src = pick_one(gene_info["tail"], wl)
    results.append({
        "cancer_type": cancer,
        "trait_code": trait_code,
        "top_gene": top_gene, "top_source": top_src,
        "tail_gene": tail_gene, "tail_source": tail_src,
    })
df = pd.DataFrame(results)
print(df.to_string(index=False))
# 存为表格
df.to_csv("/mnt/data/trait_gene_selected.csv", index=False)
```
## 方案二：只用列表自身排序取代表基因（无白名单时）
```python
for trait_code, gene_info in trait_gene_diff_dict.items():
    top_gene = gene_info["top"][0] if gene_info["top"] else None
    tail_gene = gene_info["tail"][0] if gene_info["tail"] else None
    print(trait_code, "→ top:", top_gene, "| tail:", tail_gene)
```
## 手动核对结果（基于你给出的数据 + 白名单）

| cancer_type | trait_code | top 基因（列表内） | tail 基因（列表内） | 说明 |
|---|---|---|---|---|
| BLCA | UTIKI_AT108_519 | **KRT20**（尿路上皮标志物）/ FGFR2 | **BARD1**（BRCA1 互作，肿瘤抑制） | KRT20 是膀胱/尿路上皮经典标志；BARD1 在 tail |
| BRCA | CRTOCICMNOB_GA474_5596 | **AR** / KDM6A（前列腺/乳腺相关）| **CDKN2A**（细胞周期抑制经典癌基因通路） | top 里 AGR3、TARP 也是乳腺标志物 |
| COAD | C3_COLON_ADENO_EXALLC_75 | **MYC** / CD24 / AXIN2（Wnt 通路）/ MUTYH（结直肠癌易感基因） | **CDKN2A** / CDKN2B-AS1 | top 的 MYC、AXIN2、MUTYH 均与 CRC 直接相关 |
| GBMx | COB_FG02586_3229 | FHIT（抑癌基因） | **CDK6 下游相关**…tail 中可取 **SMARCA4 / CDK4 相关通路**：建议取 **STAT6** 或 **HMGA2** 类 | tail 里有 SMARCA4（SWI/SNF，胶质瘤相关）|
| KIRC | NPG_PE06315_8813 | **PROM1**（CD133，肾癌干细胞标志）/ PAX2（肾发育关键 TF）| **RUNX2** / BARD1 | PAX2/PROM1 与肾脏高度相关 |
| LUAD | LA_GCST004744_11179 | **TP53**（top 内明确出现）| **EML4**（EML4-ALK 融合，肺腺癌经典）| 这个 trait 匹配度最高 |
| SKCM | MISCEAC_F900364_1489 | **CTNNB1**（Wnt/β-catenin，黑色素瘤相关）| **CDK6 / PDGFA** | top 还有 SLC45A2（色素相关）|
| KIRP | BBJ_Urolithiasis_76 | **SLC17A1/SLC17A3**（尿酸转运体，尿石症 GWAS 经典位点）| **HOXA9**（肾癌相关）/ SLK | SLC17A 家族是尿石症最典型基因 |

## 推荐最终输出（每个 trait 一对基因）
```python
final = {
    "CAUSALdb_UTIKI_AT108_519":        {"cancer": "BLCA", "top": "KRT20",  "tail": "BARD1"},
    "CAUSALdb_CRTOCICMNOB_GA474_5596": {"cancer": "BRCA", "top": "AGR3",   "tail": "CDKN2A"},
    "FinnGen_C3_COLON_ADENO_EXALLC_75":{"cancer": "COAD", "top": "MYC",    "tail": "CDKN2A"},
    "CAUSALdb_COB_FG02586_3229":       {"cancer": "GBMx", "top": "FHIT",  "tail": "SMARCA4"},
    "CAUSALdb_NPG_PE06315_8813":       {"cancer": "KIRC", "top": "PAX2",  "tail": "RUNX2"},
    "CAUSALdb_LA_GCST004744_11179":    {"cancer": "LUAD", "top": "TP53",  "tail": "EML4"},
    "CAUSALdb_MISCEAC_F900364_1489":   {"cancer": "SKCM", "top": "CTNNB1","tail": "CDK6"},
    "BBJ_Urolithiasis_76":             {"cancer": "KIRP", "top": "SLC17A1","tail": "HOXA9"},
}
for code, info in final.items():
    print(f"{info['cancer']} | {code}")
    print(f"   top 基因: {info['top']}")
    print(f"   tail 基因: {info['tail']}\n")
```
**选择依据说明：**
- **BLCA/top**：KRT20 是尿路上皮分化的经典标志物，与尿路感染/膀胱癌背景高度契合
- **BRCA/top**：AGR3 是乳腺癌分泌蛋白标志物；AR 在乳腺癌中也有意义
- **COAD/top**：MYC、AXIN2（Wnt 靶基因）、MUTYH（CRC 易感基因）直接命中结直肠癌核心通路
- **LUAD**：TP53 在 top 中直接出现，EML4 在 tail 中出现（EML4-ALK 是肺腺癌特征融合基因），是最完美的一对
- **SKCM/top**：CTNNB1 在黑色素瘤中经常突变激活
- **KIRP/top**：SLC17A1/SLC17A3（尿酸转运）是尿石症 GWAS 最显著的位点
你可以把白名单换成 **COSMIC Cancer Gene Census** 基因列表做更系统的筛选。
