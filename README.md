<div align="center">
  <h1>🌊 PharmaSea</h1>
  <p><strong>AI 驱动的海洋天然产物-药物靶点匹配智能体</strong></p>

  <img src="https://img.shields.io/badge/status-active-success?style=flat-square" alt="Status" />
  <img src="https://img.shields.io/badge/license-MIT-blue?style=flat-square" alt="License" />
  <img src="https://img.shields.io/badge/Python-3.10+-blue?style=flat-square" alt="Python" />
  <img src="https://img.shields.io/badge/PEAS_Agent-v1.0-orange?style=flat-square" alt="PEAS" />

  <br />
  <sub>从 30,000+ 海洋天然产物中，自动筛选对特定疾病具有潜在治疗价值的候选化合物</sub>
</div>

<br />

---

## 📖 简介

PharmaSea 是一个基于 **PEAS**（Performance, Environment, Actuators, Sensors）智能体框架的自动化筛选工具。用户只需输入一个疾病名称（如"胰腺癌"），智能体自动完成以下流程：

```
疾病（中文）
  → 翻译为英文
    → UniProt 查询疾病相关的人类蛋白质靶点
      → CMNPD 数据库检索匹配的海洋天然产物
        → PubChem 交叉验证实验数据与文献
          → LLM 综合分析 → 结构化推荐报告
```

> 🧪 **科研定位**：PharmaSea 是一个**假设生成与文献挖掘自动化工具**，定位于药物发现管线最上游。它将研究者手动需要 2-3 天的跨数据库交叉检索工作压缩到约 2 分钟，但不执行分子对接或计算化学验证——输出是对后续实验方向的建议，而非结论。

<br />

## 🧠 PEAS 框架

| 要素 | 说明 |
|------|------|
| **Performance** | 精准匹配疾病靶点与海洋天然产物活性，输出可解释的结构化分析报告 |
| **Environment** | UniProt REST API · CMNPD 本地数据库 · PubChem PUG REST API · DeepSeek API |
| **Sensors** | ① UniProt API（疾病靶点 + 疾病关联 + 支撑文献 PMID） ② CMNPD TSV（活性描述 + 定量实验数据 + 理化性质） ③ PubChem API（BioAssay 实验摘要 + 化合物关联文献） |
| **Actuators** | 规则驱动关键词生成引擎 · 五维度加权评分排序器 · Lipinski 五规则分类器 · LLM 综合分析报告生成器 |

<br />

## ⚡ 工作流程

| 步骤 | 模块 | 操作 | 数据量 |
|------|------|------|--------|
| ① | 翻译层 | LLM 将中文疾病名翻译为英文（temperature=0.1） | — |
| ② | Sensor 1 · UniProt | 查询疾病相关的人类蛋白质靶点（Swiss-Prot 已审阅条目），提取疾病注释、功能描述和支撑 PMID | ~25 靶点 |
| ③ | Sensor 2 · CMNPD | 加载 3 张本地 TSV：活性简述(13k) + 标准化实验(56k 条) + 理化性质(31k 种) | 30,000+ 化合物 |
| ④ | 匹配引擎 | 规则生成关键词 → 双通道搜索(act_br + act_std) → **五维度加权评分** → Top-30 | 8,000+ → 30 |
| ⑤ | Sensor 3 · PubChem | InChIKey 精确搜 CID → 获取 BioAssay 实验摘要 + 靶点活性 + 关联 PMID | 30 × 多端点 |
| ⑥ | Actuator · LLM | 综合分析：匹配分析 → 机制与研究阶段 → 推荐排序 + 风险提示 | 精炼报告 |

### 五维度加权评分

候选从 8,000+ 缩减到 30 个的核心机制是一个满分为 100 分的加权评分函数：

| 维度 | 满分 | 评分逻辑 |
|------|:----:|---------|
| 🔬 **靶点特异性匹配** | 30 | 基因名命中 +8/个；靶点专有词 +3/个；单蛋白靶点实验证据 +3；通用药理词不计分 |
| 📊 **定量数据丰富度** | 20 | 含 SINGLE PROTEIN 靶点数据 +10；实验记录数 log₂标度 +0~10 |
| 💊 **活性强度** | 25 | 最优效价 <100nM=25 / 100-500nM=20 / 500-1000nM=15 / 1-10μM=8 / >10μM=3 |
| 🧪 **类药性** | 15 | QED×10(≤10)；Lipinski 0违规+5、1违规+3；≥2违规不惩罚（bRo5 海洋特色） |
| 🔑 **关键词广度** | 10 | 命中关键词数 ×2(≤10) |

> **设计原则**：关键词生成完全由确定性规则引擎完成，不依赖 LLM，确保跨运行可复现。通用词如 `cytotoxic` 用于召回但不参与评分——只有基因名和靶点专有词直接命中才获得高分。

### Lipinski 五规则分类

候选分为两组呈递给 LLM：

| 分组 | 标准 | 含义 |
|------|------|------|
| **A 组** | 0-1 项违规 | 类药性好，优先开发方向 |
| **B 组** | ≥2 项违规 | 海洋特色 bRo5 化合物（高 MW/高 LogP），参考紫杉醇、环孢素 A |

<br />

## 📁 项目结构

```
PharmaSea/
├── main.py                    # 交互模式入口（六步主循环）
├── config.py                  # 全局配置（API 端点、数据文件路径、模型参数）
├── prompts.py                 # LLM 提示词模板（靶点格式化、候选格式化、分析报告结构）
├── .env                       # API 密钥（不纳入版本控制）
├── .gitignore                 # Git 忽略规则
├── requirements.txt           # Python 依赖
├── paper.md                   # 中文科技论文（设计思路 + 诚实局限 + 未来方向）
├── CMNPD_1.0_act_br.tsv       # 13,162 种化合物的简要生物活性描述
├── CMNPD_1.0_act_std.tsv      # 56,363 条标准化定量实验数据
├── CMNPD_1.0_calc_prop.tsv    # 31,561 种化合物的计算理化性质（22 个字段）
└── tools/
    ├── __init__.py
    ├── uniprot.py             # Sensor 1：UniProt 疾病靶点查询（reviewed:true + PMID 提取）
    ├── cmnpd.py               # Sensor 2：CMNPD 本地数据加载（act_br + act_std + calc_prop）
    ├── matcher.py              # 匹配引擎：关键词生成 + 双通道搜索 + 五维评分 + Lipinski 分类
    ├── pubchem.py              # Sensor 3：PubChem API（InChIKey 搜索 + BioAssay + 靶点活性 + PMID xrefs）
    └── llm_analyzer.py         # Actuator：LLM 调用（翻译 + 综合分析）
```

<br />

## 🚀 快速开始

### 环境配置

```bash
git clone https://github.com/your-username/PharmaSea.git
cd PharmaSea

# 创建 Conda 环境
conda create -n pharmasea python=3.10 -y
conda activate pharmasea
pip install -r requirements.txt
```

### 数据准备

1. 配置 `.env` 文件：
```
API_KEY=你的DeepSeek_API密钥
```

2. 将 CMNPD 数据文件放于项目根目录：
   - `CMNPD_1.0_act_br.tsv`
   - `CMNPD_1.0_act_std.tsv`
   - `CMNPD_1.0_calc_prop.tsv`

> CMNPD 数据可从 [https://www.cmnpd.org](https://www.cmnpd.org) 获取（*Lyu, C. et al. Nucleic Acids Res. 2021, 49, D509–D515*）。

### 运行

```bash
python main.py
```

输入疾病名称（如 `胰腺癌`、`阿尔茨海默病`、`乳腺癌`），等待分析完成。

<br />

## 📊 数据来源

| 数据源 | 说明 | 获取方式 |
|--------|------|----------|
| [UniProt](https://www.uniprot.org) | 蛋白质序列与功能数据库（限定 Swiss-Prot 人工审阅条目） | 免费 REST API |
| [CMNPD](https://www.cmnpd.org) | 中国海洋天然产物数据库 | 下载 TSV 文件 |
| [PubChem](https://pubchem.ncbi.nlm.nih.gov) | 全球化合物生物活性数据库 | 免费 PUG REST API |
| [DeepSeek](https://platform.deepseek.com) | 大语言模型 API | API Key（付费） |

### CMNPD 三张数据表

| 表 | 行数 | 字段 | 内容 |
|----|------|------|------|
| `act_br` | 13,162 | COMPOUND_ID, BIOACTIVITY_IN_BRIEF | 自由文本活性简述（如 `cytotoxicity against HL-60 cells`） |
| `act_std` | 56,363 | COMPOUND_ID, TARGET_NAME, TARGET_TYPE, ACTIVITY_TYPE, VALUE, UNIT, ASSAY_DESCRIPTION | 定量实验数据（IC50/GI50/Ki/MIC/EC50 等 150+ 种指标） |
| `calc_prop` | 31,561 | COMPOUND_ID, MOLECULAR_FORMULA, MOLECULAR_WEIGHT, ALOGP, HBA, HBD, PSA, QED, 肝毒性预警, SMILES, STANDARD_INCHI_KEY 等 22 个字段 | 计算理化性质 |

<br />

## 🛡️ 诚实的能力边界

PharmaSea **能够**（且仅能够）：

- ✅ 自动检索 UniProt 中的疾病-靶点关联，附带策划文献 PMID
- ✅ 在 30,000+ 海洋天然产物中快速定位与靶点关键词匹配的候选
- ✅ 交叉比对 CMNPD 定性活性和定量实验数据（IC50/GI50/Ki 等）
- ✅ 自动查询 PubChem BioAssay 实验摘要和关联文献
- ✅ 生成包含文献引用的结构化分析报告

PharmaSea **不能替代**：

- ❌ 分子对接或分子动力学模拟（当前无计算化学模块）
- ❌ 结合亲和力/选择性/ADMET 参数的定量预测
- ❌ 跨实验室 IC50 值的直接比较（数据来自异源实验条件）
- ❌ 结构层面的靶点-化合物匹配（文本匹配 ≠ 物理化学匹配）

> **请将 PharmaSea 的输出视为可追溯的假设和建议，而非结论。最终的科学判断仍在于研究者。**

<br />

## 🔮 未来方向

- [ ] **MarinLit 数据源**：替换 CMNPD 为英国皇家化学会维护的 MarinLit 数据库（人工审阅活性记录 + 受控词汇 + 原始文献直接链接）
- [ ] **结构相似性搜索**：引入 RDKit 实现 Tanimoto 指纹比对和 3D 药效团匹配，将筛选从文本匹配升级为结构匹配
- [ ] **反向匹配模式**：输入化合物 SMILES/InChIKey → 反向查询可能的靶点和适应症
- [ ] **Streamlit/Gradio 前端**：交互式 Web 界面，含进度可视化、结构式渲染、动态权重调节
- [ ] **体外/体内数据自动分类**：基于 ASSAY_DESCRIPTION 正则规则自动标注研究阶段
- [ ] **靶点映射表自动扩展**：利用 UniProt 注释自动发现新靶点的关键词

<br />

## 🛠️ 技术栈

`Python 3.10+` · `DeepSeek API` · `UniProt REST API` · `PubChem PUG REST API` · `requests` · `python-dotenv` · `PEAS Agent Architecture`

<br />

## 📝 引用

如需引用本项目所使用的公开数据，请按以下格式注明：

> CMNPD: Lyu, C.; Chen, T.; Qiang, B.; Liu, N.; Wang, H.; Zhang, L.; Liu, Z. CMNPD: A Comprehensive Marine Natural Products Database towards Facilitating Drug Discovery from the Ocean. *Nucleic Acids Res.* **2021**, 49, D509–D515.

> UniProt: The UniProt Consortium. UniProt: The Universal Protein Knowledgebase in 2025. *Nucleic Acids Res.* **2025**, 53, D523–D531.

> PubChem: Kim, S.; Chen, J.; Cheng, T.; et al. PubChem 2025 Update. *Nucleic Acids Res.* **2025**, 53, D1201–D1210.

如需引用 PharmaSea 的设计思路和方法论，请参考项目附带的 `paper.md`。

<br />

## 📄 许可证

MIT License

<br />

<div align="center">
  <sub>海洋药物与健康课程项目 · 2026 年 6 月</sub>
</div>
