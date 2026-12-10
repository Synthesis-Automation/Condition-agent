# Answers-3 — Round-3 十题逆合成修订交付包（火山 ID 2134996404）

- 打包日期：**2026-12-10（Round-3 终版；以 Round-2 终版为底稿，仅处理改变路线/采购/实验判断的点，已闭合修复与证据不回退）**
- 唯一工作规范：**SKILL-v5**。独立投料 ≤8 步、首步 20 mmol 基准、单步分离收率 ≥10%、全路线指定构型 ≥0.1%；004 仅要求相对构型，其余九题要求绝对构型。
- **本环境无平台提交回执，包内全部产物状态为“已生成/待提交”，不称“已提交”。** 平台提交由用户侧执行。
- 分级计数：**可投定稿 5（001/002/003/004/008）｜工作稿 4（005/006/007/010，仅交付工作稿，不出终稿答卷/HTML）｜降级 1（009，留痕答卷零改动）**。
- 收率口径：定稿题无同底物实测，单步收率均标 `assumption`（规划假设），与文献实测严格分列、拆分写清分母；工作稿不编造收率/条件，未复核 dr/ee 标“待 CRO/以原文为准”。

## 目录结构

```
Answers-3/
├── 000_README.md                         本说明
├── 00_十行表-round3-2134996404.md         十行表（状态 / 本轮最重要改变 / 仍需核实一点）
├── 答卷/                                  6 份主答卷（5 定稿 + 009 降级留痕）
├── 工作稿/                                4 份 working-memo（均含 Round-3 指针/勘误横幅）
├── 离线HTML/                              6 个离线合成路线 HTML（SVG 内嵌、零 src/href 外链）
└── round3深化与证据/                      十题 Round-3 深化件、evidence JSON、RWMol 核验结构与标注图
```

## 主文档清单与 MD5（2026-12-10 实测）

| 文件 | 题 | 类型 | 状态 | MD5 |
|---|---|---|---|---|
| 答卷/001_…-001.md | 001 | 正式答卷 | ✅ 定稿（targetcheck=**warn** 预期保留） | `666b620d551669ed953f713cf2fd1ed9` |
| 答卷/002_…-002.md | 002 | 正式答卷 | ✅ 定稿（锁定采购 S-溴酯 CAS 101703-35-9） | `b9ec6798950cb312b5b7f58e31818e7a` |
| 答卷/003_…-003.md | 003 | 正式答卷 | ✅ 定稿（压力情景 2.40% FAIL 待 CRO，不软化） | `5642a80b398b9284fe34e6eea2a8188b` |
| 答卷/004_…-004.md | 004 | 正式答卷 | ✅ 定稿（仅相对构型；targetcheck=ok） | `37f70fcdbca5b51ffebd7a561f1b4e42` |
| 答卷/008_…-008.md | 008 | 正式答卷 | ✅ 定稿（7 步，附 S-B 定制前提；(S)-CBS 112022-81-8） | `8ded828541c923e2aab077326b2d8b5c` |
| 答卷/009_…-009.md | 009 | 留痕答卷（降级横幅） | ⛔ 降级（**与 Round-2 完全一致、零改动**） | `34a3c3fd88323a6f7049cf8e47a28f19` |
| 工作稿/005_working-memo.md | 005 | 工作稿 | ⚠️ 工作稿（短臂化学纠错，新增 R3 横幅） | `c7ce7a64177abf5df5af89e8b309f63a` |
| 工作稿/006_working-memo.md | 006 | 工作稿 | ⚠️ 工作稿（首选改自由基 5-exo-trig） | `612b328025226f7f5de150b75bb9ea1a` |
| 工作稿/007_working-memo.md | 007 | 工作稿 | ⚠️ 工作稿（顺序乙隐藏氢化步，下限 ≥10） | `0cd5cf3b52e210d124f638d9c318d75d` |
| 工作稿/010_working-memo.md | 010 | 工作稿 | ⚠️ 工作稿（中心分类纠错＋aldol 4–5 步） | `8ea8c6ba1d8f8f321ed54ce990918832` |
| 离线HTML/001…009-合成路线.html | — | 离线 HTML | 6 个，零外链 | 001 `f94250db…`／002 `534b3b53…`／003 `4f81f486…`／004 `7f2bc31a…`／008 `0086ce9f…`／009 `cdadc300…` |

## Round-3 证据目录（`round3深化与证据/00X/`）

- **定稿 5 题**：各 `00X_round3_evidence.json`（本轮校准/纠错的结构化证据）；004 另含 `refs/nmr_distance_prediction_r3.txt`（MMFF94 endo/exo 各 24 构象距离），008 另含 `structures/I3_R3.svg/png`。
- **005**：`005-round3-deepening.md`、`005_round3_evidence.json`、`verified_structures_005_r3.json`（S2–S5/L2 逐结构，短臂还原脱氧核验）。
- **006**：deepening＋evidence＋`structures/R3_*.svg/png`（自由基前体标注、5-exo 新键产物）。
- **007**：deepening＋evidence＋`verified_structures_007_r3.json`＋`structures/R3_orderB_*.svg/png`（顺序乙 B1/B2 三态）。
- **009**：`009-round3-deepening.md`、`009_round3_evidence.json`（E1–E7 乐观八步、碳账 C6→C15 净闭合）。
- **010**：`010-round3-deepening.md`、`010_round3_evidence.json`（中心分类与 aldol 活化核验，含溴代前体 C16H23BrO3）。

## 终检硬指标（脚本核验通过）

1. **离线 HTML**：6 个，外部资源 `src/href="http…"` 命中 **0**（XML namespace 不计），内联 SVG 8–19 个、无 `<img>`，可完全离线打开。
2. **双侧 MD5 一致**：十题 `problem00X` 工作目录与 `/mnt/session/outputs/retrosynthesis/problem00X` 镜像**同名文件 MD5 零差异**；6 份顶层答卷、5 个定稿 HTML 与工作目录源件 MD5 全部一致（009 留痕件 `34a3c3fd…` 未改动）。镜像未收录的 46 项均为 backup/量化检索临时件等非交付中间件。
3. **JSON/CSV 可解析**：扫描 **89 个 JSON、80 个 CSV 全部可解析、无空 CSV**。
4. **targetcheck 纪律**：001=**warn**（骨架连接一致、末步未指定）按预期保留、不修回 ok；004=**ok**（连接与立体完全一致）。
5. **无越界产出**：工作稿 005/006/007/010 无顶层终稿答卷/HTML；009 维持降级留痕。
6. **无虚假提交**：全库无“提交成功”主张，统一“已生成/待提交、未见回执不称已提交”。

## 完整交付物位置（本包之外的镜像原件）

- 答卷原件：`/mnt/session/outputs/STEM逆合成比赛-答卷-2134996404-00X.md`
- 离线 HTML 原件：`/mnt/session/outputs/retrosynthesis/00X-合成路线.html`
- 十题工作目录（route JSON、route_steps/materials CSV、verified 结构、SVG、review HTML、Round-2/3 全部证据）：`/mnt/session/outputs/retrosynthesis/problem001…problem010/`
- 原料库核验基于 `/workspace/materials/retrosynthesis.xlsx`（20855 分子）；**库内 0 命中 ≠ 市场不可购，库外/定制渠道与实际库存、交期须另行核对**。

## 未授权事项（不执行，仅登记）

湿实验与小试、SciFinder/Reaxys 等商业数据库、平台提交、物料下单均**无授权**。各题“仍需核实一点”见 `00_十行表-round3-2134996404.md`；在 CRO/供应商/平台侧给出实测或回执前，相关状态不得更新为“已验证/已提交”。
