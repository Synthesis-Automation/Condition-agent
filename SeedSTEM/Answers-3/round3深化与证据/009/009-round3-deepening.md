# 009 Round-3 深化：M1+M2 乐观八步逐投料展开 ＋ 被合并操作/拆开步数账（解释为何 ≥10）＋ 最值得找的新实验先例 ＋ 旧七步归档

> 性质：**降级题（唯一）的 Round-3 深化，仍非可投定稿**。承接 `009-round2-verdict.md`、`redesign/` 的 M1/M2/M4 升级蓝图与 `routes_m_upgrade_experiment.json`（E1–E7 七节点）。本文件落实 round-3 四项要求：①把 M2 头段＋M1 尾段明确排成**乐观八步逐投料**；②逐项指出被合并的操作与支持步骤、拆开后步数，解释诚实账为何 ≥10；③写明最值得找的新实验先例（题录经 Crossref 核验）；④旧 v4 七步正文归档指针。可表征结构均 RDKit 复核，零占位、零编造收率。日期 2026-12-10。

## 0. 一句话结论

M1+M2 在**最乐观、且三个 bespoke 步（MHAT 关环、芳构、BCS 扩环）各一次成功**的假设下可排成 **8 次独立投料**，碳账 C6→C10→C13→C14→C15 闭合无超碳；但这 8 步里有 **1 个隐藏前置（甲基二酮自制）＋2 处把两个操作合并计 1 步（Johnson-Claisen 前的烯丙醇制备、保护-氧化）＋1 处把 ≥2 轮芳构乐观记 1 轮**，如实拆开后为 **10–11 步**，与最贴近文献 Banwell 的 10 步量级互证。新增 **Psathyrin A（JACS 2025，同 Fe(acac)₃/PhSiH₃ MHAT 建第三全碳季碳）** 等对口先例把 E3 闸门证据上调，但 propellane 三交汇点面选择仍无同底物实测。**009 维持 v5 降级，不产出可投终稿。**

## 1. M1+M2 乐观八步逐投料（RDKit 锚点＋库内/外＋乐观假设）

碳账主线：步1 C6 → 步2（＋MVK 4C）C10 → 步3/4（＋3C）角式 C13 → 步7 BCS（＋1C）C14 demethoxy → 步8 OMe（＋1C）C15 目标。

| 乐观步 | 投料/正向转化 | 结构锚点（RDKit） | 关键试剂库内/外 | 本步“乐观”在何处 | 证据级 |
| --- | --- | --- | --- | --- | --- |
| **1** | 1,3-环戊二酮 α-甲基化 → 2-甲基-1,3-环戊二酮 | C6 起始 | 1,3-环戊二酮 **#2345 在库**；2-甲基二酮**库外** | E1 的**隐藏前置**：库外甲基二酮须由库内母体自制，名义七节点版未单列 | 成熟通法，收率 assumption |
| **2（E1）** | L-脯氨酸催化 Robinson annulation（＋MVK）→ 对映纯 Hajos–Parrish hydrindenedione | **C10H12O2 [5,6] IK `MLGZOEZDCPTPDI`** | L-脯氨酸 **#20510 在库**；MVK **库外** | 假设脯氨酸对环戊二酮体系一次给高 ee（源头定 R、免末端 SFC） | 方法学外推，ee 待实测 |
| **3（E2）** | 制烯丙醇 ＋ Johnson–Claisen 重排（原乙酸三乙酯）建全碳季碳、植 γ,δ-不饱和酯侧链 | 推进至约 C13 前段（无预编 SMILES，待实测重建） | 原乙酸三乙酯 **#9341/#21055 在库** | **合并 2 操作**：烯丙醇还原制备 ＋ 重排记 1 步；侧链长度须精确匹配步4 | assumption（Kingsbury Birch 81% 单 dr 为旁证） |
| **4（E3）** | Fe(acac)₃/PhSiH₃ **MHAT** 烯烃-烯酮自由基关第三环 → 角式 [5,6,6]（propellane 三交汇） | 目标 C13 角式三环（bespoke，product_smiles 留空） | PhSiH₃ **#16937 在库**；Fe(acac)₃ 待核 | **最大闸门**：假设三交汇点面选择一次给对构型、不返工 | assumption，无同底物 dr |
| **5（E4）** | TIPSOTf 制烯醇硅醚-选择性氧化 → phenol/p-quinol 芳构化前体 | C13 含氧前体（随步4 实测结构定） | TIPSOTf **#12775 在库** | **合并 2 操作**：保护 ＋ 氧化脱氢记 1 步；多官能团化学选择性待验 | assumption |
| **6（E5）** | DDQ（或等价）氧化脱氢芳构 → 芳香 phenol B0 类 | 芳香 [5,6,6]（模型 `CC12CCc3ccccc3C1CCC2` C14H18 已验） | DDQ 待采购核 | 假设**一轮**芳构；旧 v4 的 R5 实测同类需 **≥2 轮**独立 NBS/DBU | assumption |
| **7（E6）** | TMS-重氮甲烷 **BCS** 形式 1C 插入，phenol→tropone 六扩七 | **C14H16O [5,6,7] IK `NZSAOXRBAFSYET`**（RDKit 验 [5,6,6]→[5,6,7]、＋1C） | TMSD **#20561 在库**；Al(OTf)₃ #11243 候选 | **bespoke**：假设角式三交汇点 BCS 区域选择正确；TMSD 易爆须低温 | 方法学外推（harringtonolide 实测外推） |
| **8（E7）** | O-甲基化 → 2-甲氧基卓酮目标 | **C15H18O2 [5,6,7] IK `GJVSJWFNVMTDMU`（＝题面）** | 碳酸二甲酯 **#1740 在库** | 假设 O- vs C-甲基化化学选择性、无 tropone 加成竞争 | assumption |

RDKit 复核：BCS 模型环径 **[5,6,6]→[5,6,7]**、碳 **C14H18→C15H20（＋1C）**；E6 demethoxy 与 E7 目标环径均 [5,6,7]；全链无超碳（对照 round-2 旧稿 C16 vs C15 的超 1 碳硬伤已消除）。

## 2. 被合并操作/支持步骤与拆开账（乐观 8 → 诚实 ≥10）

| 乐观步 | 隐藏/被合并内容 | 如实拆开后的独立投料 | 增量 |
| --- | --- | --- | --- |
| 步1 | 名义七节点（JSON E1–E7）未计的库外甲基二酮**支持前置** | 甲基化独立 1 步（本八步版已计入，故名义 7→8） | 基准 |
| 步3（E2） | Johnson–Claisen 需要先有**烯丙醇**（酮/酯还原制备），重排本身另 1 步 | 烯丙醇制备 1 ＋ 重排 1 ＝ **2 步** | **＋1** |
| 步5（E4） | 烯醇硅醚**保护** 与 选择性**氧化/脱氢**是两次投料 | 保护 1 ＋ 氧化 1 ＝ **2 步** | **＋1** |
| 步6（E5） | 稠合环芳构化逐轮 −H2，旧 R5 证明常需 **≥2 轮** | 乐观 1 轮；现实 2 轮 | **＋1（条件性）** |
| 步4/步7 | MHAT 面选择、BCS 区域选择两个 bespoke，失败须返工/换条件 | 每次返工另计，研究现实不确定 | ＋n（不入乐观账） |

**步数结论**：乐观 8（含前置、三处合并全部成立且 bespoke 一次成功）；把步3、步5 的合并如实拆开即 **10 步**；若芳构需两轮则 **11 步**；bespoke 返工再加。这与 round-2 五方案裁决（C1=13、theoretical/碳蓝图 ≥10–11、M 升级 8–10 待验证）及 **Banwell Liriosmaside A 从更简单 [6,6] 边稠合 decalenone 起同断键仍 10 步（ChemistryOpen 2025, 14, e202500011, PMC12368893）** 三方互证：本题更难的角式 propellane [5,6,6] 无理由短于 10。

## 3. 最值得找的新实验先例（针对最大闸门 E3，题录 Crossref 核验）

| 优先级 | 文献（已核验） | 可迁移的实测事实 | 对 009 的价值 |
| --- | --- | --- | --- |
| **★1（最对口）** | **Total Synthesis of (−)-Psathyrin A Enabled by Radical Cyclization，*JACS* 2025, 147, 32365–32369，DOI 10.1021/jacs.5c11534（PMC12426916）** | **Baran 还原烯烃偶联：Fe(acac)₃/PhSiH₃/EtOH 的 MHAT 烯烃-烯酮自由基环化，建四元环并确立第三个全碳季碳中心，excellent yield，主非对映体 C2 构型正确** | 与 E3 **试剂体系完全相同**、同为“MHAT 关环建第三个全碳季碳”，是把 E3 从纯 assumption 拉向有同类型实测的**首要补证目标**；须读全文取其底物结构、dr/收率与面选择来源 |
| ★2 | Dactyloquinone A / Spiroetherone A，*Angew. Chem.* 2025, 137，DOI **10.1002/ange.202505270** | MHAT 生叔自由基、分子内加成建环（＋quinol–enedione 重排） | 补强 MHAT 叔自由基关环与含氧重排的联用范式 |
| ★3 | Okayama 大学：angular triquinane via stereoselective decarboxylative **Giese** at angular position of diquinane（光氧化还原，角位建季碳→aldol 关 angular triquinane，检索级） | 在 diquinane 角位立体选择建全碳季碳、再关第三环 | 与 009 角式 [5,6,6] 第三环/角季碳**骨架最贴近**，是 MHAT 之外的备选闸门方案；须补 DOI/全文 |
| ★4（尾段 BCS） | Harringtonolide benzenoid→troponoid，*Nat. Commun.* 2024, s41467-024-48586-6；区域可控 phenol→tropone 4 步序列 *JACS Au* 2025, 5, 1213, **10.1021/jacsau.4c01067** | PhI(OAc)₂ 氧化去芳构化给 quinol（62%）→ BCS 扩环，区域可控 | 支撑 E6/E5 的 phenol→tropone 尾段与区域选择，供 BCS 小试条件设计 |

**最值得先做的一件检索/取全文**：Psathyrin A（★1）全文——若其 MHAT 关环底物的环系/季碳邻接关系与 009 的 propellane 三交汇点足够接近、且给出高 dr，则 E3 的同骨架证据缺口可显著收窄；当前仅据摘要/题录，按“仅摘要/检索结果”标注，不得据此报收率。

## 4. 旧 v4 七步正文归档（不留痕改动）

- 旧名义七步路线（含超 1 碳、I2 占位、R5 幻影三硬伤）的留痕正文与产物**原样保留、不修改**：答卷 `STEM逆合成比赛-答卷-2134996404-009.md`（卷首已挂 v5 降级声明）、`route009.json`/`route_steps.csv`/`route_out/`、横幅 HTML `009-合成路线.html`、`009-v5-audit-memo.md`、`i2_correct.json`、`v5_audit/`。
- 归档关系：v4 七步＝**已判不可投的历史留痕**；C1 13 步研究路线（`redesign/009-C1-research-route-memo.md`）＝方法开发账本；theoretical MHAT+BCS（`009-theoretical-lit-anchored-route.md`）＝机理研究方案；**本文件的 M1+M2 乐观八步＝证据更强、试剂更对口的升级版研究蓝图**，四者均非 v5 合规定稿。
- 卷首降级声明继续有效；本文件仅作为 round-3 深化指针追加，不回改留痕正文与 HTML。

## 5. 裁决与可重启条件（维持降级）

- **009 在 SKILL-v5 红线（独立投料 ≤8、零占位、关键成键有同骨架立体证据、逐轮计步）内仍无可投路线**：唯一名义 ≤8 的写法依赖三处操作合并与三个 bespoke 一次成功，如实拆开 ≥10；E3（propellane MHAT 面选择）、E6（角式 BCS 区域选择）无同底物实测。
- 可重启条件（沿用 round-2 verdict §D）：(a) 取得 hydrindane 交汇点一步建三原子角式六元环并给 dr/绝对构型的同型先例，使角式段 ≤2 步、全程 ≤8；(b) IMDA/级联一次生成角式三环且前体装配 ≤6 步、手性由库内脯氨酸体系定义；(c) Psathyrin 类 MHAT 全文证实三交汇点面选择可高 dr 复刻到本骨架；(d) 用户授权 >8 步研究计划或高级对映纯定制三环中间体（选项 B，定制件内部步数不入账、全程标 assumption）。
- 湿实验/商业库：E1/E3/E6 小试、MHAT 面选择、BCS 区域选择、芳构逐轮均无授权不可自行执行；家族身份（guaiane/phaeocaulisin）仍需 SciFinder/Reaxys 核查（M4），本环境无商业库权限。

## 6. 本轮产物
- 本文件 `009-round3-deepening.md`；结构化证据 `009_round3_evidence.json`。
- 复用未改：round-2 逐碳账/R3-R5 实测/五方案裁决、`redesign/` 全部蓝图与 RDKit 断言、库核（L-脯氨酸 #20510、1,3-环戊二酮 #2345、TMSD #20561、PhSiH₃ #16937、原乙酸三乙酯 #9341、TIPSOTf #12775、碳酸二甲酯 #1740）。降级纪律：不产出可投终稿 HTML/答卷，仅镜像 outputs 供重启复用。
