# A3｜文稿定位、引用合规与投稿检查表

日期：2026-12-26
目标期刊：*Analytical Chemistry*（ACS）；备选顺序见 `../reports/阶段4_R_repro与AC冲刺路线.md` §4。

## 一、定位一句话

把社区已提出的可追溯性警示（MassBank issue #63、Akhondi 2012、Deng 2026、Díaz-Galiano 2026）转化为**全库量化审计 + 外部权威归因 + 可测 MS2 后果 + 可执行校验器**，并给出由阴性校准结果导出的**逐字段审计 / 谱图可区分性双轴报告框架**。

**核心论点边界**：
- 可写：注释字段冲突普遍存在；冲突源于 SMILES 立体丢失而非 deposited InChIKey；跨库复用存在立体剥离外溢与命名异质；立体剥离使留一法检索准确率下降 21.75 pp（严格分母）；现行校验放行 98.88% 主类冲突；综合评分不可校准误注释。
- 不可写：首次发现立体丢失、首次提出双层键、综合评分可筛选误注释、跨库立体大规模丢失、本方法确证了化学结构正确性。

## 二、标题候选（均无 "first" 类措辞）

1. *Quantitative Traceability Audit of Nontargeted HRMS Annotations: Field-Level Discrepancies, External Attribution, and Measurable MS2 Misannotation Consequences*
2. *From Metadata Completeness to Spectral Discriminability: A Two-Axis Traceability Audit Framework for Public HRMS Spectral Libraries*
3. *Traceability Failures in Public HRMS Annotation Records and Their Consequences for Stereoisomer Library Searching*

## 三、Introduction 必须正面引用的先例（见 `04_reference_audit.json`）

| 编号 | 先例 | 引用责任 |
|---|---|---|
| R1 | Díaz-Galiano et al., *Anal. Chem.* 2026;98(21):15273–15276 | 点明本刊近期对注释可追溯性的编辑呼吁；Cover Letter 直接挂钩。注意：Crossref 类型为 journal-article，正文自称 communication，文稿勿误标为 "Editorial" |
| R2 | Deng et al., *Metabolites* 2026;16(7):435 | 正面承认双层结构键（stereo/connectivity key）与策展框架，并明确其局限性陈述构成本研究动机；不得写 "first" |
| R3 | Akhondi et al., *J. Cheminformatics* 2012;4:35 | 通用化学库标识符不一致及立体化学贡献 |
| R4 | MassBank-data issue #63 (2019) | 维护者公开确认仅校验分子式、不校验 InChI 与 SMILES 结构一致性 |
| R5 | Hoffmann et al., *Anal. Chem.* 2019;91(5):3302–3310 | mzTab-M 报告标准与字段映射 |
| R6–R10 | Neumann 2026、Schymanski 2014、Sumner 2007、Alygizakis 2023、Hecht 2024 | 数据源、置信度框架、最小报告标准、评分与清洗工具背景 |

**引文更正**：阶段 3 报告将 Hoffmann 2019 写作 "Anal Chem 91:12615"，核验后应为 **91(5):3302–3310**（DOI 10.1021/acs.analchem.8b04310）；本稿及后续文件以核验值为准。

## 四、禁用措辞清单

| 禁用 | 原因 | 替换写法 |
|---|---|---|
| first / novel / unprecedented / never reported | 已有 R2–R4 先例 | "quantifies", "extends prior warnings to a full-library audit" |
| validated / confirmed identification | 无标准品确证 | "deposited-InChIKey-indexed leave-one-out retrieval" |
| score predicts / filters misannotation | A1 校准阴性（AUC 0.541） | "discrepancy category and spectral discriminability are reported separately" |
| massive cross-library stereo loss | R_repro_stereo 独立库 86.74% | "composite breakage: 8.08% stereo-stripped spillover plus 44.43% name reproducibility" |
| complete / solves traceability | 仅覆盖可读公共库与字段层 | "provides a deterministic, machine-checkable minimum report" |

## 五、Discussion 必写局限（草稿见 `02_discussion_limitations_draft.md`）

1. 无仪器标准品确证；留一法检索真值来自 deposited InChIKey，属于索引一致性而非绝对化学正确性。
2. GNPS2 的 `inchikey` 可能由内部 SMILES 派生，`R_repro_stereo` 为可复现性上界。
3. `R_repro_name` 仅 44.43%（独立库），受名称规范化规则与同义名习惯影响，已如实报告。
4. 碰撞能精确匹配分层 n = 0（MassBank `COLLISION_ENERGY` 字符串高度异质），不报告该分层结论。
5. MetaboLights MAF 仅覆盖 4 项研究、11 张表、14,333 行，不能外推至全部已发表研究。
6. A1 阴性结果：综合评分 AUC = 0.541（新增误注释 0.482），不得用作误注释筛选器。

## 六、AC 投稿合规检查表

| 项 | 状态 | 证据 / 文件 |
|---|---|---|
| 数据与软件可用性声明 | 已具备 | `README.md`、`pyproject.toml`、`.zenodo.json`、`schema/`、`examples/`；已归档于 Zenodo，DOI 10.5281/zenodo.25654091 |
| 机器可读最小报告字段 | 已具备 | `schema/traceaudit_minimal_report.schema.json`（8 项必填） |
| 与社区标准字段映射 | 已具备 | `schema/mztabm_mapping.json`（mzTab-M 2.0-M/2.1） |
| 单元测试与 CI | 已具备 | 13 项单测通过；`.github/workflows/tests.yml`；`results/stage6_a2_release_check.json` |
| 先例正面引用与禁用措辞 | 已具备 | `01_introduction_draft.md`、`04_reference_audit.json` |
| Cover Letter 挂社论 | 已具备 | `03_cover_letter.md` |
| 图表齐备 | 已具备 | `figures/fig1`–`fig7`，300 dpi，PNG + PDF |
| 阴性结果如实报告 | 已具备 | `阶段5_A1评分校准与双轴框架.md`；A1 与 CE 分层 n=0 |

## 七、降级路径（若 AC 认为方法学增量不足）

- Technical Note（*Analytical Chemistry*）：保留审计 + 校验器 + 双轴框架，压缩 MS2 机制讨论。
- 按既定选刊规则：首选 *Analytical and Bioanalytical Chemistry*（IF 4.1，化学 2 区，首决约 15 天），次选 *Journal of Cheminformatics*（IF 7.9，化学 2 区/新锐 1 区 Top），保底 *Analyst*。1/2 区或高水平目录期刊不考虑版面费，仍以符合性与录用可行性为先。
