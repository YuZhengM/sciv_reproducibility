# 细胞类型与细胞状态分类
基于 Herring et al. (2022) Cell 论文中人前额叶皮层（PFC）从胎儿期到成年期的单核转录组图谱，对 78 个细胞亚群进行分类如下：
---
## 一、总体分类框架
| 细胞大类 | 数量 | 说明 |
|---------|------|------|
| **PN（兴奋性投射神经元）** | 24 | 按皮层分层（L2/3, L4, L5/6） |
| **IN（抑制性中间神经元）** | 31 | MGE 或 CGE 来源 |
| **Astro（星形胶质细胞）** | 6 | 发育与成熟状态 |
| **ODC（少突胶质细胞）** | 6 | 含 OPC |
| **Micro（小胶质细胞）** | 2 | 常驻与外周 |
| **Vas（血管相关细胞）** | 3 | 内皮/周细胞/成纤维 |
| **Poor Quality（背景/低质量）** | 1 | 非真实细胞群 |
---
## 二、详细分类
### 1️⃣ PN（兴奋性投射神经元）— 共 24 个亚群
#### PN 发育中（未成熟）
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **PN_dev** | 发育中锥体神经元 | 胎儿/早期发育 | MEIS2, UNC5D, FOXG1, DCX |
| **L2/3_CUX2_dev-1** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2, FGF13 |
| **L2/3_CUX2_dev-2** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2, STMN2 |
| **L2/3_CUX2_dev-3** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2 |
| **L2/3_CUX2_dev-4** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2 |
| **L2/3_CUX2_dev-5** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2 |
| **L2/3_CUX2_dev-6** | L2/3 发育中神经元 | 未成熟 | SATB2, CUX2 |
| **L2/3_CUX2_dev-fetal** | L2/3 胎儿神经元 | 胎儿期 | SATB2, FAM19A2, CUX2 |
| **L4_RORB_dev-2** | L4 发育中神经元 | 未成熟 | RORB, SATB2 |
| **L4_RORB_dev-fetal** | L4 胎儿神经元 | 胎儿期 | RORB, FOXP2, FOXP1 |
| **L5/6_TLE4_dev** | L5/6 TLE4 发育中神经元 | 未成熟 | SOX5, TLE4, NFIB, BCL11B |
| **L5/6_THEMIS_dev-1** | L5/6 THEMIS 发育中神经元 | 未成熟 | THEMIS, SATB2 |
| **L5/6_THEMIS_dev-2** | L5/6 THEMIS 发育中神经元 | 未成熟 | THEMIS, SATB2 |
#### PN 成熟（Mature）
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **L2_CUX2_LAMP5** | L2 成熟神经元 | 成熟 | CUX2, CAMK2A, LAMP5 |
| **L2_CUX2_LAMP5_dev** | L2 LAMP5+ 神经元 | 发育中→过渡 | CUX2, LAMP5 |
| **L3_CUX2_PRSS12** | L3 成熟神经元 | 成熟 | CUX2, PRSS12, CAMK2A |
| **L4_RORB_LRRK1** | L4 成熟神经元 | 成熟 | RORB, LRRK1, FOXP2 |
| **L4_RORB_MME** | L4 成熟神经元 | 成熟 | RORB, MME, FOXP2 |
| **L4_RORB_MET** | L4 成熟神经元 | 成熟 | RORB, MET, FOXP2 |
| **L5/6_TLE4_SCUBE1** | L5/6 TLE4 成熟神经元 | 成熟 | TLE4, SCUBE1, FOXP2 |
| **L5/6_TLE4_SORCS1** | L5/6 TLE4 成熟神经元 | 成熟 | TLE4, SORCS1, FOXP2 |
| **L5/6_TLE4_HTR2C** | L5/6 TLE4 成熟神经元 | 成熟 | TLE4, HTR2C, FOXP2 |
| **L5/6_THEMIS_CNR1** | L5/6 THEMIS 成熟神经元 | 成熟 | THEMIS, CNR1 |
| **L5/6_THEMIS_NTNG2** | L5/6 THEMIS 成熟神经元 | 成熟 | THEMIS, NTNG2 |
---
### 2️⃣ IN（抑制性中间神经元）— 共 31 个亚群
#### MGE 来源（MGE-derived）
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **MGE_dev-1** | MGE 发育中中间神经元 | 早期发育 | LHX6, SOX6, DLX1, DLX2 |
| **MGE_dev-2** | MGE 发育中中间神经元 | 早期发育 | LHX6, SOX6, DLX1, DLX2 |
| **PV_dev** | PV 发育中中间神经元 | 未成熟 | LHX6, PVALB, SLIT2 |
| **PV_WFDC2** | PV 中间神经元 | 成熟亚型 | LHX6, PVALB, WFDC2 |
| **PV_SULF1** | PV 中间神经元 | 成熟亚型 | LHX6, PVALB, SULF1 |
| **PV_SULF1_dev** | PV 中间神经元 | 发育中 | LHX6, PVALB, SULF1 |
| **PV_SCUBE3** | PV-SCUBE3 中间神经元 | 成熟亚型 | SCUBE3, LHX6 |
| **PV_SCUBE3_dev** | PV-SCUBE3 中间神经元 | 发育中 | SCUBE3, LHX6 |
| **PV_SST** | PV-SST 稀有中间神经元 | 成熟/特殊 | PVALB, SST, KIAA1199, FAM19A4 |
| **SST_TH** | SST 中间神经元 | 成熟亚型 | SST, LHX6, TH |
| **SST_B3GAT2** | SST 中间神经元 | 成熟亚型 | SST, LHX6, B3GAT2 |
| **SST_STK32A** | SST 中间神经元 | 成熟亚型 | SST, LHX6, STK32A |
| **SST_BRINP3** | SST 中间神经元 | 成熟亚型 | SST, LHX6, BRINP3 |
| **SST_CALB1** | SST 中间神经元 | 成熟亚型 | SST, LHX6, CALB1 |
| **SST_CALB1_dev** | SST 中间神经元 | 发育中 | SST, LHX6, CALB1 |
| **SST_ADGRG6** | SST 中间神经元 | 成熟亚型 | SST, LHX6, ADGRG6 |
| **SST_ADGRG6_dev** | SST 中间神经元 | 发育中 | SST, LHX6, ADGRG6 |
#### CGE 来源（CGE-derived）
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **CGE_dev** | CGE 发育中中间神经元 | 早期发育 | DLX1, DLX2, DCX |
| **VIP_dev** | VIP 发育中中间神经元 | 未成熟 | GAD1, VIP, CALB2 |
| **VIP_HS3ST3A1** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, HS3ST3A1 |
| **VIP_CHRM2** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, CHRM2 |
| **VIP-KIRREL3** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, KIRREL3 |
| **VIP_CRH** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, CRH |
| **VIP_ADAMTSL1** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, ADAMTSL1 |
| **VIP_ABI3BP** | VIP 中间神经元 | 成熟亚型 | VIP, CALB2, ABI3BP |
| **VIP_DPP6** | VIP 中间神经元 | 成熟亚型（加速成熟） | VIP, CALB2, DPP6 |
| **VIP_PCDH20_dev** | VIP 中间神经元 | 发育中 | VIP, PCDH20 |
| **CCK_RELN** | CCK 中间神经元 | 成熟亚型 | RELN, CCK, SV2C |
| **CCK_MC4R** | CCK 中间神经元 | 成熟亚型 | CCK, MC4R |
| **ID2_dev** | ID2 中间神经元 | 发育中（延长迁移） | ID2, DCX |
| **ID2_CSMD1** | ID2 中间神经元 | 成熟亚型 | ID2, CSMD1, RELN |
#### LAMP5+ 神经胶质样细胞（NGFCs）
| 亚群 | 细胞类型 | 细胞状态 | 起源 | 标记基因 |
|------|---------|---------|------|---------|
| **LAMP5_CA1** | LAMP5-NOS1 NGFC | 成熟（MGE 来源） | MGE | LAMP5, NOS1, CA1 |
| **LAMP5_NMBR** | LAMP5-NDNF（canopy cells） | 成熟（L1 特化） | CGE | LAMP5, NDNF, NMBR |
| **LAMP5_LCP2** | LAMP5-CCK NGFC | 成熟（CGE 来源） | CGE | LAMP5, CCK, LCP2 |
---
### 3️⃣ Astro（星形胶质细胞）— 共 6 个亚群
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **Astro_dev-1** | 发育中星形胶质细胞 | 未成熟 | MEIS2, LINC01158, SLC1A3 |
| **Astro_dev-2** | 发育中星形胶质细胞 | 未成熟 | MEIS2, LINC01158 |
| **Astro_dev-3** | 发育中星形胶质细胞 | 未成熟 | MEIS2, LINC01158 |
| **Astro_SLC1A2_dev** | 发育中星形胶质细胞 | 未成熟（过渡） | SLC1A2, SLC1A3 |
| **Astro_SLC1A2** | 成熟星形胶质细胞 | 成熟 | AQP4, SLC1A2, SLC1A3 |
| **Astro_GFAP** | 成熟星形胶质细胞（反应性/纤维型） | 成熟 | GFAP, AQP4, SLC1A2 |
---
### 4️⃣ ODC / OPC（少突胶质谱系）— 共 7 个亚群
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **OPC** | 少突胶质前体细胞 | 前体/增殖态 | PDGFRA, OLIG1, OLIG2 |
| **Oligo_mat** | 成熟少突胶质细胞 | 成熟髓鞘化 | MAG, MOG, PLP1 |
| **Oligo-1** | 少突胶质细胞 | 分化/过渡 | MAG, PLP1 |
| **Oligo-2** | 少突胶质细胞 | 分化/过渡 | MAG, PLP1 |
| **Oligo-3** | 少突胶质细胞 | 分化/过渡 | MAG, PLP1 |
| **Oligo-4** | 少突胶质细胞 | 分化/过渡 | MAG, PLP1 |
| **Oligo-5** | 少突胶质细胞 | 分化/过渡 | MAG, PLP1 |
---
### 5️⃣ Micro（小胶质细胞）— 共 2 个亚群
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **Micro** | 常驻小胶质细胞 | 稳态 | C1QA, C1QB, PTPRC |
| **Micro_out** | 外周/异常小胶质细胞 | 异常/可能低质量 | C1QA, NRGN |
---
### 6️⃣ Vas（血管相关细胞）— 共 3 个亚群
| 亚群 | 细胞类型 | 细胞状态 | 标记基因 |
|------|---------|---------|---------|
| **Vas_CLDN5** | 内皮细胞 | 成熟 | CLDN5 |
| **Vas_PDGFRB** | 周细胞/平滑肌细胞 | 成熟 | PDGFRB |
| **Vas_TBX18** | 成纤维样细胞 | 成熟 | TBX18 |
---
### 7️⃣ Poor Quality（非真实细胞群）— 1 个
| 亚群 | 说明 |
|------|------|
| **BKGR_NRGN** | 背景环境 RNA / 低质量细胞核（高 NRGN、THY1 表达，高线粒体比例），非真实细胞类型。论文 Figure S6D-F 论证该群代表 ambient RNA 污染 |
---
## 三、总结统计
| 大类 | 亚群数 | 发育中 | 成熟 |
|------|--------|--------|------|
| PN | 24 | 13 | 11 |
| IN (MGE) | 17 | 6 | 11 |
| IN (CGE) | 14 | 4 | 10 |
| Astro | 6 | 4 | 2 |
| ODC/OPC | 7 | 1 (OPC) | 6 |
| Micro | 2 | 0 | 2 |
| Vas | 3 | 0 | 3 |
| 背景 | 1 | — | — |
| **总计** | **78** | **28** | **45** |
---
## 四、关键生物学意义
1. **时空发育编码**：`dev` 后缀标记未成熟状态，跨越胎儿期到出生后早期；成熟亚群以特定表面标记命名
2. **IN 双重起源**：MGE 来源（PV, SST）与 CGE 来源（VIP, ID2, CCK）有不同成熟时间线
3. **LAMP5+ NGFC 异质性**：三种 LAMP5+ 亚型具有不同发育起源（MGE vs CGE），但功能可能趋同（记忆巩固）
4. **髓鞘化进程**：OPC→ODC 转变始于婴儿期，持续到成年
5. **成熟梯度**：PN 成熟遵循皮层"inside-out"规律（深层先于浅层），而 IN 成熟不遵循出生日期顺序



这份文件里的缩写含义整理如下：
## 一、细胞大类缩写
| 缩写 | 全称 | 中文名 |
|------|------|--------|
| **PN** | Projection Neuron | 兴奋性投射神经元（锥体神经元） |
| **IN** | Interneuron | 抑制性中间神经元 |
| **MGE** | Medial Ganglionic Eminence | 内侧神经节隆起（中间神经元主要起源之一） |
| **CGE** | Caudal Ganglionic Eminence | 尾侧神经节隆起（中间神经元另一主要起源） |
| **Astro** | Astrocyte | 星形胶质细胞 |
| **ODC** | Oligodendrocyte | 少突胶质细胞 |
| **OPC** | Oligodendrocyte Progenitor Cell | 少突胶质前体细胞 |
| **Micro** | Microglia | 小胶质细胞 |
| **Vas** | Vascular cells | 血管相关细胞 |
| **NGFC** | Neurogliaform Cell | 神经胶质样细胞（L1 层的抑制性细胞） |
## 二、皮层分层缩写（L2/3、L4、L5/6）
- **L2/3** = 第 2/3 层（浅层），常用标记 **CUX2**
- **L4** = 第 4 层，常用标记 **RORB**
- **L5/6** = 第 5/6 层（深层），常用标记 **TLE4**、**THEMIS**
## 三、亚群命名中的后缀
- **dev** = developing，表示**发育中/未成熟状态**（如 `L2/3_CUX2_dev-1`）
- **fetal** = 胎儿期特有状态（如 `L2/3_CUX2_dev-fetal`）
- 数字后缀（-1、-2…）= 同一类型下的不同转录组亚群
## 四、常见细胞亚型标记缩写（分子标记基因）
| 缩写 | 含义 |
|------|------|
| **PV** | Parvalbumin 小白蛋白阳性中间神经元 |
| **SST** | Somatostatin 生长抑素阳性中间神经元 |
| **VIP** | Vasoactive Intestinal Peptide 血管活性肠肽阳性中间神经元 |
| **ID2** | ID2 阳性中间神经元 |
| **CCK** | Cholecystokinin 胆囊收缩素阳性中间神经元 |
| **LAMP5** | LAMP5 阳性神经元（含 NGFC） |
## 五、血管相关细胞
| 缩写 | 含义 |
|------|------|
| **Vas_CLDN5** | CLDN5⁺ 内皮细胞（endothelial） |
| **Vas_PDGFRB** | PDGFRB⁺ 周细胞/平滑肌细胞（pericyte/SMC） |
| **Vas_TBX18** | TBX18⁺ 成纤维样细胞（fibroblast-like） |
## 六、其他
- **BKGR** = Background，即背景环境污染群（ambient RNA / 低质量细胞核）
- **PFC** = Prefrontal Cortex，前额叶皮层
- **Figure S6D-F** = 论文补充图 6 的 D–F 分图（用于论证 BKGR_NRGN 为环境 RNA 污染）
如需某个具体基因缩写（如 MEIS2、TLE4 等）的详细解释，也可以告诉我。

