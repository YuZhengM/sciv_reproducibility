## 一、10 个亚聚类的细胞类型/状态注释
这些亚聚类全部来自 SKCM **恶性黑色素瘤细胞**，所以注释的是“细胞状态”而非不同谱系。按当前主流分类框架（Tirosh/Vergnadt 等提出的分化轴）逐一定义：

| 亚聚类 | 细胞状态注释 | 英文标注（建议用于图/表） | 注释依据 |
|--------|-------------|--------------------------|---------|
| **sub1** | **分化态黑色素细胞（成熟色素细胞）** | Differentiated melanocyte (MITF-high) | OCA2 +1.66（黑色素体膜蛋白）、SLC45A2/PMEL/MITF 高、PRAME/AXL 最低——色素合成机器全面激活 |
| **sub0** | **分化态黑色素细胞（黑色素合成活跃型）** | Differentiated melanocyte (melanogenesis-high) | PMEL/MLANA/SOX10 高，与 sub1 同属分化端，区别是 melanosomal 基因（PMEL/MLANA）相对更强 |
| **sub4** | **不完全分化黑色素细胞** | Partially differentiated melanocyte (OCA2-high) | 仅 OCA2 高、其余色素基因塌陷——色素化进程不完整，可能是分化中间产物 |
| **sub7** | **过渡态黑色素瘤细胞** | Transitory melanoma cell | 全基因无显著信号，处于各状态之间的转换过程 |
| **sub6** | **间充质样黑色素瘤细胞（倾向型）** | MES-like melanoma cell (PRAME+) | PRAME +0.92 + MITF 高但色素基因阴性——去分化启动但色素程序未完全关闭 |
| **sub5** | **间充质样黑色素瘤细胞** | MES-like melanoma cell | PRAME +1.25、NGFR +0.38，典型 MES-like |
| **sub9** | **间充质样黑色素瘤细胞（强）** | MES-like melanoma cell (PRAME-high) | PRAME +2.15 全表最高，最强的去分化/MES 信号，常与治疗耐药相关 |
| **sub3** | **神经嵴样黑色素瘤细胞** | Neural crest-like (NC-like) melanoma cell | NGFR +2.37 全表最高 + PRAME/HMGA1/SOX10 高——最经典的 NC-like 组合 |
| **sub2** | **未分化黑色素瘤细胞（DCT+/ZIC5+ 干细胞样）** | Undifferentiated melanoma cell (DCT-high, ZIC5-high) | DCT +1.70、ZIC5 +1.64、EDNRB/ETV5 高——保留干细胞样标记但色素程序关闭 |
| **sub8** | **未分化黑色素瘤细胞（ZIC5+/AXL+ 侵袭型）** | Undifferentiated melanoma cell (ZIC5/AXL-high, invasive) | ZIC5 +1.48、AXL +1.24、GATA1 +0.96、SOX10/MITF 全表最低——最具侵袭潜能的状态 |

## 二、归并为 5 个大状态（用于主图展示）
如果要简化展示，可以归并为论文常用的 5 个状态：
```
① Differentiated（分化）       →  sub1, sub0
② Partially differentiated     →  sub4
③ Transitory（过渡）           →  sub7
④ MES-like（间充质样/去分化）  →  sub6, sub5, sub9
⑤ Undifferentiated / NC-like   →  sub3, sub2, sub8
```
## 三、生物学含义补充（写结论时可用）
1. **分化轴完整呈现**：从 sub1/sub0（MITF/OCA2 主导，增殖、色素化）→ sub5/6/9（PRAME 主导，去分化、耐药）→ sub3/2/8（NGFR/ZIC5/AXL 主导，侵袭、NC 样），正好复现 Tirosh 2016 Science 提出的黑色素瘤细胞状态轴。
2. **两条不同的去分化路径**：
   - **PRAME/HMGA1 路径**（sub5/6/9）：基因活性证据指向间充质转化方向；
   - **ZIC5/AXL/NGFR 路径**（sub3/2/8）：指向神经嵴/干细胞样方向。这两条路径的区分是这份数据的亮点，说明“去分化”不是单一状态。
3. **临床提示**：sub9（PRAME-high）和 sub8（AXL-high）通常与**免疫治疗/靶向治疗耐药**和**不良预后**相关，可作为重点关注亚群；sub1/sub0 分化态细胞对 BRAF/MEK 抑制剂相对敏感（MITF-high 依赖）。
4. **局限说明**：sub4 和 sub7 的注释置信度较低（前者只有一个基因支撑，后者无信号），建议用更多 marker（如色素相关 TYRP1、MLANA 蛋白水平）或轨迹分析（monocle3/RNA velocity）验证它们在分化轴上的位置。





明白了，按您确认的数据对应关系修正：**聚类 9 = PRAME 2.15 + MITF 1.64（Intermediate），聚类 3 = NGFR 2.37 + PRAME 1.83（NC-like）**。
## 最终判定结果
| 聚类 | MITF | SLC45A2 | OCA2 | AXL | NGFR | PRAME | MKI67 | 状态判定 | 依据 |
|------|------|---------|------|-----|------|-------|-------|---------|------|
| 1 | 0.80 | 0.93 | **1.66** | -1.20 | -0.01 | -1.13 | 0.05 | **Diff. mel** ✓ | OCA2/SLC45A2/MITF 色素共高 |
| 0 | -0.73 | **0.86** | -0.53 | 0.27 | -0.26 | -0.33 | 0.64 | **Uncertain** | 仅 SLC45A2 高，不足以定态（倾向 melanocytic） |
| 4 | -0.73 | -0.73 | 0.68 | 0.05 | -1.29 | 0.00 | 0.89 | **Uncertain（Proliferative / Melanocytic）** | MKI67 0.89 与 OCA2 0.68 弱矛盾 |
| 6 | **1.50** | -0.66 | -0.17 | 0.38 | 0.13 | 0.92 | -0.15 | **Melanocytic (MITF-high)** ✓ | MITF 1.50 单基因定态 |
| 5 | 1.16 | -0.73 | -0.36 | -0.21 | 0.38 | **1.25** | -0.42 | **Intermediate/Transitional** ✓ | PRAME 与 MITF 矛盾共高 |
| 9 | **1.64** | -0.87 | -0.50 | 0.14 | 0.73 | **2.15** | -0.55 | **Intermediate/Transitional** ✓ | PRAME 2.15 与 MITF 1.64 矛盾共高 → 过渡态 |
| 3 | 0.72 | -1.05 | -0.72 | -0.14 | **2.37** | **1.83** | -0.88 | **NC-like** ✓ | NGFR 2.37 单基因定态（PRAME 1.83 共存，提示去分化/免疫逃逸） |
| 7 | 0.39 | 0.02 | 0.14 | -0.19 | 0.04 | 0.00 | 0.18 | **Uncertain** | 全部接近 0，无信号 |
| 2 | -0.29 | -1.29 | -0.94 | **0.91** | -0.17 | 0.46 | -1.12 | **MES-like** ✓ | AXL 0.91 单基因定态 |
| 8 | -1.21 | -1.36 | -0.89 | **1.24** | -0.36 | 0.10 | -0.23 | **MES-like** ✓ | AXL 1.24 单基因定态 |
## 结论汇总
| 分化状态 | 聚类 | 决定性 marker |
|---------|------|--------------|
| **Diff. mel** | 1 | OCA2, SLC45A2, MITF |
| **Melanocytic (MITF-high)** | 6 | MITF |
| **NC-like** | 3 | NGFR |
| **MES-like** | 2, 8 | AXL |
| **Intermediate/Transitional** | 5, 9 | PRAME + MITF |
| **Uncertain** | 0, 4, 7 | — |
## 代码
```python
cell_type_map = {
    1: 'Diff. mel',
    0: 'Uncertain (SLC45A2+ only)',
    4: 'Uncertain (Proliferative/Melanocytic)',
    6: 'Melanocytic (MITF-high)',
    5: 'Intermediate/Transitional',
    9: 'Intermediate/Transitional',
    3: 'NC-like',
    7: 'Uncertain (no signal)',
    2: 'MES-like',
    8: 'MES-like',
}
_gene_score_group_.obs['cell_type'] = (
    _gene_score_group_.obs['sub_cluster_label'].astype(int).map(cell_type_map)
)
```



**简要结论：这篇文章确认了四种细胞状态的存在，但正文中只提到了少量核心标志基因（如 MITF、AXL、SOX10、NGFR），完整的 marker/签名基因列表在 Supplementary Material（补充材料）里**——而且它大概率是**沿用 Tsoi et al. 2017 的基因签名体系**，而非自创。
## 📄 文章里实际出现了哪些 marker 信息
从正文可抓到的线索：
| 状态 | 正文提到的基因/描述 | 出处 |
|------|-------------------|------|
| 总框架 | "melanoma cell states can be identified by the expression of **MITF and AXL**" —— MITF^low/AXL^high 为去分化细胞 |  |
| Undifferentiated & Neural crest-like | 均为 low MITF / high AXL |  |
| Neural crest-like | NGFR、SOX10、ERBB3 表达较高（相对于 undifferentiated） |  |
| Undifferentiated | NGFR、SOX10、ERBB3 **更低**，是比 NC-like 更去分化的状态 |  |
| Melanocytic | 强富集色素相关基因（pigmentation gene sets），失去神经嵴签名 |  |
| Transitory | 同时富集神经嵴和色素相关基因集（混合特征） |  |
⚠️ 注意：（Tsoi 2017, *Cell Reports*）才是这套四分类的**原始定义来源**，Lancet 这篇文章是在其基础上做治疗响应分析，"transitory" 等术语直接继承自此。
## 🔍 如何拿到完整 marker 基因列表
该文补充材料页面在您给的链接中（`#supplementary-material` 锚点处），需要下载的通常是：
1. **Supplementary Table（基因签名表）** —— 一般是一个 Excel，包含四种状态各自的 signature gene list（按倍数变化/排名排序）
2. **Supplementary Methods** —— 会写明签名如何构建（很可能是引用 Tsoi 2017 的 C1–C4 subtype 基因集，或用 GSEA/GSVA 打分）
## ✅ 直接可用的实用建议（结合您的 scRNA 数据）
### 方案 A：用文章同源的经典 marker 做验证
这是文献通用的四态 marker 集（可先用于 dotplot/UMAP 快速核对）：

| 状态                    | 核心 Marker 基因                                                   |
|-----------------------|----------------------------------------------------------------|
| **Melanocytic**       | *MITF, MLANA, PMEL, TYRP1, DCT, SLC45A2, RAB38*                |
| **Transitory**        | 神经嵴+色素混合：*MITF(中), SOX10(中), PMEL(中), NGFR(低中), TGFBI, COL4A1* |
| **Neural crest-like** | *NGFR, SOX10, ERBB3, EDNRB, MET*（MITF 低）                       |
| **Undifferentiated**  | *AXL, FN1, VIM, TGFBI, SMAD3*（MITF、SOX10 均低）                   |

### 方案 B：用基因集打分（更符合原文做法）
如果您下载到了补充表的签名基因列表，用 `scanpy` 的 `sc.tl.score_genes` 对每个状态打分，取最高分作为该细胞的归属：
```python
# signature 从补充材料 Excel 中读取，例如：
melanocytic_sig = ['MITF','MLANA','PMEL','TYRP1','DCT','SLC45A2']
transitory_sig  = [...]   # 补充表
nc_sig          = ['NGFR','SOX10','ERBB3','EDNRB']
undiff_sig      = ['AXL','FN1','VIM','SMAD3']
for name, sig in [('Melanocytic', melanocytic_sig),
                  ('Transitory', transitory_sig),
                  ('Neural crest-like', nc_sig),
                  ('Undifferentiated', undiff_sig)]:
    sc.tl.score_genes(adata, sig, score_name=f'{name}_score')
# 取最高分状态
score_cols = ['Melanocytic_score','Transitory_score',
              'Neural crest-like_score','Undifferentiated_score']
adata.obs['cell_state'] = adata.obs[score_cols].idxmax(axis=1).str.replace('_score','')
```
## 📌 行动清单
1. ✅ 打开您给的链接页面底部 **Supplementary Material** 区域，下载 Supplementary Table（通常是 S2/S3/S4 之类的 Excel）
2. ✅ 查看里面是否有"cell state signature / gene list"字样 —— 有就直接用
3. ✅ 若补充表只给 GSEA 用 gene set 而非逐基因 marker，就按方案 B 打分
4. ✅ 文章正文和补充方法里若注明签名来自 **Tsoi et al. 2017**，也可以直接去那篇（PMC5953834）的补充材料拿原始基因集
需要的话，您可以补充材料下载后把文件内容贴给我，我帮您解析出四种状态的精确基因列表并写好打分代码。
