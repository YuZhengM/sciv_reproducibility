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






## 按分化状态判定（严格依据基因）
参考判定逻辑：
- **Diff. mel**：MITF + 色素基因（OCA2/SLC45A2/PMEL/MLANA/TYR/DCT/RAB38）共高
- **NC-like**：NGFR、ZIC5、SOX10（无色素）、EDNRB、HOXD8
- **MES-like**：AXL、JUN/FOS（AP-1/侵入态）
- **Intermediate/Transitional**：PRAME、HMGA1 等状态模糊基因主导
- 
| 聚类 | 基因证据 | 判定 | 说明 |
|------|---------|------|------|
| 1 | OCA2 1.66 / SLC45A2 0.93，色素基因明确共高 | **Diff. mel** ✓ | 可确定 |
| 0 | SOX10 1.07 + PMEL/MLANA/SLC45A2 色素共高 | **Melanocyte（SOX10+ 色素+）** | 色素明确，但 SOX10 高使“完全分化”存疑 → 标 **Diff. mel（SOX10+）** 或直接不确定 |
| 4 | 仅 HMGA1 1.42，无状态基因 | **不确定** | HMGA1 只是增殖/未分化相关，不能单独定状态 |
| 6 | 仅 MITF 1.50 明确，PRAME/JUN 并列低 | **MITF-high**，状态不确定 | 单 MITF 无法区分 Diff. mel vs Intermediate |
| 5 | PRAME 1.25 + MITF 1.16 | **Intermediate/Transitional** | PRAME（未分化）与 MITF（分化）矛盾共高 → 混合态 |
| 9 | PRAME 2.15 + MITF 1.64 | **Intermediate/Transitional** | 同上 |
| 3 | NGFR 2.37 + PRAME 1.83 | **NC-like** ✓ | NGFR 是经典未分化/NC 标志，可确定 |
| 7 | 无基因 >0.5 | **不确定** | 无任何信号 |
| 2 | DCT 1.70（色素/黑色素细胞）+ ZIC5 1.64（NC-like）矛盾共高 | **不确定（DCT 与 ZIC5 冲突）** | 两状态基因同时高，无法判定 |
| 8 | ZIC5 1.48（NC-like）+ AXL 1.24（MES-like）矛盾共高 | **不确定（NC-like 与 MES-like 冲突）** | 两状态基因同时高，无法判定 |
## 结论（真正能确定的状态只有 3 个）
| 聚类 | 分化状态 |
|------|---------|
| 1 | **Diff. mel** |
| 3 | **NC-like** |
| 5, 9 | **Intermediate/Transitional**（PRAME/MITF 共高，可确定是“混合态”） |
| 0 | Diff. mel（SOX10+）— 色素确定，SOX10 存疑 |
| 4 | 不确定（仅 HMGA1-high） |
| 6 | 不确定（仅 MITF-high） |
| 7 | 不确定（无信号） |
| 2 | 不确定（DCT 与 ZIC5 冲突） |
| 8 | 不确定（NC-like 与 MES-like 冲突） |
## 代码
```python
cell_type_map = {
    1: 'Diff. mel',
    0: 'Diff. mel (SOX10+)',
    4: 'Uncertain (HMGA1-high)',
    6: 'Uncertain (MITF-high)',
    5: 'Intermediate/Transitional',
    9: 'Intermediate/Transitional',
    3: 'NC-like',
    7: 'Uncertain (no signal)',
    2: 'Uncertain (DCT vs ZIC5 conflict)',
    8: 'Uncertain (NC-like vs MES-like conflict)',
}
_gene_score_group_.obs['cell_type'] = (
    _gene_score_group_.obs['sub_cluster_label'].astype(int).map(cell_type_map)
)
```
**核心要点**：真正能一锤定音的只有 **聚类 1（Diff. mel）、聚类 3（NC-like）、聚类 5/9（Intermediate）**；其余聚类都因基因冲突（0/2/8）或信号不足（4/6/7）而无法判定，注释中如实写出冲突/不足的基因即可。
