
以下是我当前可用的化学工具与资源（均为实测存在的版本/文件）：

1. 计算化学软件栈（Python，已验证）
   库	版本	用途
   RDKit	2026.09.3	SMILES 解析/规范化（保留立体化学）、手性中心识别、分子式、官能团分析、分子结构图绘制、子结构/精确结构匹配
   pandas	3.0.5 + openpyxl	读取 Excel 原料库
   PyMuPDF	1.27.2	PDF 文本提取、页面渲染为 PNG（用于人工核查结构图/反应式/扫描页）
   Pillow	13.0.0	图像处理
   NumPy 、 requests	—	数值计算、网页获取
2. 辅助脚本（/workspace/retrosynthesis-tools/）
   molecule_check.py：输入 SMILES → 输出规范 isomeric SMILES 、分子式、立体中心列表，并生成 SVG 结构图（明确标注：仅检查结构表示，不验证反应可行性）
   render_pdf.py：按页码把 PDF 渲染成 2× 分辨率 PNG，供我用视觉方式核查论文中的反应式和结构图
   inventory-info.json / runtime-versions.json：原料库与运行环境的元数据和校验信息
3. 本地原料库
   路径：/workspace/materials/retrosynthesis.xlsx（sheet1，20,855 条记录，SMILES 无缺失，sha256 已登记）
   字段：序号、名称、规格型号、 CAS 、 SMILES；来源 https://retrosynthesis.tos-cn-beijing.volces.com/smiles.xlsx
   匹配方式：RDKit 规范化 + 保留立体化学的结构匹配，报告序号/名称/CAS/SMILES
   注意：库内收录 ≠ 供应商现货，库存需另行核对；立体异构体不能只按名称匹配
4. 文献与采购证据检索
   Web Search / Web Fetch：可检索并抓取公开合法的论文、专利、供应商页面，记录标题、 DOI/URL 、年份、页码/图号及对当前底物的适用程度；拿不到全文的会标注"仅摘要/检索结果"
   无 SciFinder / Reaxys 等商业数据库，不会谎称使用过；不下单、不申请商业库权限
5. 文件与交付
   读取：/mnt/session/uploads（您的上传，只读，支持图片/PDF/分子文件）
   中间文件：/workspace/retrosynthesis；最终交付：/mnt/session/outputs/retrosynthesis
   默认交付：summary.md、routes.json、route_steps.csv、带标签的分子/路线结构图；涉及论文时附 references.csv 和关键 PDF 页预览
   能力边界
   我做的是文献与结构层面的逆合成分析（断键方案、正向反应校验、采购可得性证据、风险标注），不做实验室验证，不编造收率/条件，推断与文献事实会分开标明。
