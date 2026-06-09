# 匹配引擎：将疾病靶点与海洋天然产物活性数据进行匹配

import math

from tools.cmnpd import search_by_activity, search_by_std_activity


# ═══════════════════════════════════════════════════════════════
#  候选排序权重分布
# ═══════════════════════════════════════════════════════════════
#
#  维度               │ 满分  │ 说明
#  ───────────────────┼───────┼──────────────────────────────────
#  靶点特异性匹配      │  30   │ 基因名/靶点专有词命中 (每个基因命中+8, 最多24)
#                      │       │ 通用药理词命中 (每个+2, 最多6)
#  ───────────────────┼───────┼──────────────────────────────────
#  定量数据丰富度      │  20   │ 含SINGLE PROTEIN靶点数据 +10
#                      │       │ 实验记录数 (log₂标度, 最多+10)
#  ───────────────────┼───────┼──────────────────────────────────
#  活性强度            │  25   │ <100nM = 25, 100-500nM = 20,
#                      │       │ 500-1000nM = 15, 1-10μM = 8,
#                      │       │ >10μM = 3, 无定量 = 0
#  ───────────────────┼───────┼──────────────────────────────────
#  类药性              │  15   │ QED × 10 (最多+10)
#                      │       │ Lipinski 0违规 +5, 1违规 +3
#  ───────────────────┼───────┼──────────────────────────────────
#  关键词广度          │  10   │ 匹配关键词数 × 2 (最多+10)
#  ───────────────────┼───────┼──────────────────────────────────
#  合计                │ 100   │
# ═══════════════════════════════════════════════════════════════


# ── 生物医学通用停用词（高频泛词，不具靶点特异性）──
_STOPWORDS = {
    "receptor", "factor", "protein", "cell", "human", "type",
    "alpha", "beta", "gamma", "delta", "epsilon", "domain",
    "binding", "associated", "related", "like", "family",
    "subunit", "chain", "form", "member", "complex",
    "growth", "tumor", "antigen", "kinase", "inhibitor",
    "subfamily", "precursor", "variant", "isoform", "signal",
    "transcription", "nuclear", "membrane", "cytoplasmic",
    "secreted", "expressed", "induced", "regulated",
    "positive", "negative", "large", "small", "major",
    "regulator", "response", "specific", "active",
    "activity", "receptor", "gene", "site", "site-",
    "cellular", "surface", "acid", "dependent", "containing",
    "interacting", "element", "recognition",
}

# ── 通用药理活性关键词 ──
_GENERAL_KW = [
    "anticancer", "antitumor", "cytotoxic", "cytotoxicity",
    "antiproliferative", "apoptosis", "antineoplastic",
    "anti-inflammatory", "antibacterial", "antiviral",
    "antifungal", "antioxidant", "neuroprotective",
]

# ── 靶点特异性关键词映射 ──
_TARGET_MAP = {
    "egfr":    ["egfr", "epidermal growth factor receptor"],
    "kras":    ["kras", "k-ras"],
    "vegfr":   ["vegfr", "vegf", "vascular endothelial growth factor"],
    "her2":    ["her2", "erbb2"],
    "alk":     ["alk", "anaplastic lymphoma kinase"],
    "braf":    ["braf"],
    "pi3k":    ["pi3k", "pi3kca", "pi3 kinase"],
    "akt":     ["akt", "akt1", "akt2", "akt3"],
    "mtor":    ["mtor"],
    "tp53":    ["p53", "tp53"],
    "bcl2":    ["bcl-2", "bcl2"],
    "parp":    ["parp", "parp1", "parp2"],
    "cdk":     ["cdk", "cyclin-dependent kinase"],
    "top2":    ["top2", "topoisomerase ii"],
    "top1":    ["top1", "topoisomerase i"],
    "hdac":    ["hdac", "histone deacetylase"],
    "hsp90":   ["hsp90", "heat shock protein 90"],
    "nfkb":    ["nf-kb", "nfkb", "nf-kappab"],
    "stat3":   ["stat3"],
    "cox":     ["cox-2", "cox2", "cyclooxygenase"],
    "mapk":    ["mapk", "map kinase"],
    "erk":     ["erk1", "erk2", "erk1/2"],
    "jnk":     ["jnk", "jnk1", "jnk2"],
    "wnt":     ["wnt", "beta-catenin"],
    "notch":   ["notch"],
    "hedgehog":["hedgehog", "sonic hedgehog"],
    "ar":      ["androgen receptor"],
    "er":      ["estrogen receptor", "er-alpha", "er-beta"],
    "gr":      ["glucocorticoid receptor"],
    "src":     ["src", "c-src"],
    "abl":     ["abl", "bcr-abl"],
    "jak":     ["jak", "jak1", "jak2", "jak3"],
    "syk":     ["syk"],
    "btk":     ["btk", "bruton"],
    "met":     ["c-met", "hgfr"],
    "ros1":    ["ros1"],
    "ret":     ["ret"],
    "fgfr":    ["fgfr", "fgfr1", "fgfr2"],
    "pdgfr":   ["pdgfr", "pdgfr-alpha", "pdgfr-beta"],
    "flt3":    ["flt3"],
    "kit":     ["c-kit"],
}


def generate_keywords_from_targets(targets: list) -> tuple:
    """
    根据靶点列表生成搜索关键词，同时标记每个词的来源类型。

    返回:
        (keyword_list, keyword_meta_dict)
        keyword_meta_dict: {keyword_lower: {"type": "gene"|"target"|"general"|"protein_word"}}
    """
    kw_type = {}  # keyword → type

    # ── 类型1: general — 通用药理活性词 ──
    for kw in _GENERAL_KW:
        kw_type[kw.lower()] = "general"

    for target in targets:
        gene = target.get("gene", "").lower()
        name = target.get("name", "").lower()

        # ── 类型2: target — 靶点映射专有词 ──
        for key, values in _TARGET_MAP.items():
            gene_matched = (gene == key)
            name_matched = (
                f" {key} " in f" {name} "
                or f" {key}-" in f" {name} "
                or f"-{key} " in f" {name} "
            )
            if gene_matched or name_matched:
                for v in values:
                    kw_type[v.lower()] = "target"

        # ── 类型3: gene — 基因名本身 ──
        if gene and len(gene) >= 2:
            kw_type[gene] = "gene"

        # ── 类型4: protein_word — 蛋白质名中提取的词 ──
        for word in name.replace(",", " ").replace("(", " ").replace(")", " ").replace("/", " ").split():
            word = word.strip("-.")
            if len(word) > 4 and word.lower() not in _STOPWORDS:
                kw_type[word.lower()] = "protein_word"

    # ── 后处理：过滤 ──
    forbidden = {"ar", "er", "gr", "met", "kit", "ros", "ret"}
    filtered = {}
    for kw, typ in kw_type.items():
        if kw in _STOPWORDS:
            continue
        if len(kw) < 2:
            continue
        if kw.isdigit():
            continue
        if kw in forbidden:
            continue
        filtered[kw] = typ

    return list(filtered.keys()), filtered


# ── 活性值类型 → 是否为效价指标 ──
_POTENCY_TYPES = {"ic50", "gi50", "ki", "ec50", "kd", "ic90", "ic70", "ed50"}


def _best_potency_nm(std_activities: list, props: dict) -> float | None:
    """
    从 std_activities 中提取最佳效价值（转换为 nM）。

    只考虑效价类指标（IC50/GI50/Ki/EC50/Kd），
    自动换算常见单位（nM/μM/mM/ug.mL⁻¹）。

    返回最小 nM 值，若无有效数据返回 None。
    """
    mw = None
    if props:
        raw_mw = props.get("molecular_weight", "")
        try:
            mw = float(raw_mw)
        except (ValueError, TypeError):
            pass

    best = None

    for sa in std_activities:
        at = sa.get("activity_type", "").strip().lower()
        if at not in _POTENCY_TYPES:
            continue

        raw_val = sa.get("value", "").strip()
        if not raw_val:
            continue
        try:
            val = float(raw_val)
        except (ValueError, TypeError):
            continue

        unit = sa.get("unit", "").strip().lower()

        # 换算到 nM
        if unit == "nm":
            nm = val
        elif unit in ("um", "μm", "umol/dm3"):
            nm = val * 1000
        elif unit == "mm":
            nm = val * 1_000_000
        elif unit == "m":
            nm = val * 1_000_000_000
        elif unit == "pm":
            nm = val / 1000
        elif unit in ("ug.ml-1", "ug/ml", "μg.ml-1"):
            if mw and mw > 0:
                # nM = (μg/mL / MW_g/mol) × 10⁶
                nm = (val / mw) * 1_000_000
            else:
                continue  # 无法换算，跳过
        elif unit in ("ng/ml", "ng.ml-1"):
            if mw and mw > 0:
                nm = (val / 1000 / mw) * 1_000_000
            else:
                continue
        else:
            continue  # 未知单位，跳过

        if nm <= 0:
            continue
        if best is None or nm < best:
            best = nm

    return best


def _score_candidate(c: dict, kw_meta: dict) -> float:
    """
    五维度加权评分 (0-100)。

    维度:
      1. 靶点特异性匹配  30 pts
      2. 定量数据丰富度  20 pts
      3. 活性强度        25 pts
      4. 类药性          15 pts
      5. 关键词广度      10 pts
    """
    score = 0.0
    matched_kws = c.get("_matched_kw_list", [])
    std_acts = c.get("std_activities", [])
    props = c.get("properties", {})

    # ────────── 维度1: 靶点特异性匹配 (30 pts) ──────────
    gene_hits = 0
    target_hits = 0
    general_hits = 0
    protein_hits = 0

    for kw in matched_kws:
        typ = kw_meta.get(kw.lower(), "general")
        if typ == "gene":
            gene_hits += 1
        elif typ == "target":
            target_hits += 1
        elif typ == "general":
            general_hits += 1
        elif typ == "protein_word":
            protein_hits += 1
        else:
            general_hits += 1

    # 基因名命中: 每个 8 分，最多 24
    score += min(gene_hits * 8, 24)
    # 靶点专有词命中: 每个 3 分，最多 6 (补充)
    score += min(target_hits * 3, 6)
    # 通用词命中不算分（太泛）
    # 蛋白名分词命中: 每个 1 分，最多 3
    score += min(protein_hits, 3)

    # 额外：std 中有 SINGLE PROTEIN 靶点且 target_name 含基因名 → 直接靶点证据
    gene_set = {kw for kw, meta in kw_meta.items() if meta == "gene"}
    for sa in std_acts:
        if sa.get("target_type") == "SINGLE PROTEIN":
            tname = sa.get("target_name", "").lower()
            for g in gene_set:
                if g in tname or tname in g:
                    score += 3  # 有直接靶点结合实验证据
                    break

    # ────────── 维度2: 定量数据丰富度 (20 pts) ──────────
    n_std = len(std_acts)

    # 有 SINGLE PROTEIN 靶点数据 = 10 pts
    has_protein = any(
        sa.get("target_type") == "SINGLE PROTEIN" for sa in std_acts
    )
    if has_protein:
        score += 10

    # 实验记录数 (log₂ 标度, 最多 10 pts)
    if n_std > 0:
        score += min(math.log2(n_std + 1) * 2, 10)

    # ────────── 维度3: 活性强度 (25 pts) ──────────
    best_nm = _best_potency_nm(std_acts, props)
    if best_nm is not None:
        if best_nm < 100:
            score += 25        # sub-100nM: 强效
        elif best_nm < 500:
            score += 20        # 100-500nM: 很好
        elif best_nm < 1000:
            score += 15        # 500-1000nM: 良好
        elif best_nm < 10000:
            score += 8         # 1-10μM: 中等
        else:
            score += 3         # >10μM: 较弱
    # 无定量效价数据 = 0 分（只靠文本匹配的候选在这里吃亏，合理）

    # ────────── 维度4: 类药性 (15 pts) ──────────
    if props:
        try:
            qed = float(props.get("qed_weighted", 0) or 0)
        except (ValueError, TypeError):
            qed = 0.0
        score += min(qed * 10, 10)   # QED 0→0, QED 1→10

    violations = c.get("lipinski_violations", 99)
    if violations == 0:
        score += 5
    elif violations == 1:
        score += 3
    # ≥2 violations: 0 bonus (but not penalized — bRo5 can still work)

    # ────────── 维度5: 关键词广度 (10 pts) ──────────
    score += min(len(matched_kws) * 2, 10)

    return score


def match(activity_data: dict, targets: list,
          std_data: list = None, prop_data: dict = None) -> list:
    """
    执行匹配：在活性数据中搜索与靶点相关的化合物
    同时搜索简要活性描述（act_br）和标准化实验数据（act_std）

    参数：
    - activity_data: act_br 数据 {COMPOUND_ID: BIOACTIVITY_IN_BRIEF}
    - targets: UniProt 靶点列表
    - std_data: act_std 标准化实验数据（可选）
    - prop_data: calc_prop 计算属性数据（可选）

    返回：候选化合物列表，按五维度加权评分降序排列
    """
    keywords, kw_meta = generate_keywords_from_targets(targets)

    gene_count = sum(1 for v in kw_meta.values() if v == "gene")
    target_count = sum(1 for v in kw_meta.values() if v == "target")
    general_count = sum(1 for v in kw_meta.values() if v == "general")
    protein_count = sum(1 for v in kw_meta.values() if v == "protein_word")
    print(f"   生成 {len(keywords)} 个搜索关键词 (基因名:{gene_count} 靶点词:{target_count} 通用词:{general_count} 蛋白分词:{protein_count})")

    # ── 搜索简要活性描述 ──
    br_candidates = search_by_activity(activity_data, keywords)
    print(f"   [act_br] 匹配到 {len(br_candidates)} 个候选化合物")

    # ── 搜索标准化实验数据 ──
    std_matches = {}
    if std_data:
        std_matches = search_by_std_activity(std_data, keywords)
        print(f"   [act_std] 匹配到 {len(std_matches)} 个候选化合物（含定量活性数据）")

    # ── 合并两种数据源的候选 ──
    all_compound_ids = set()
    for c in br_candidates:
        all_compound_ids.add(c["compound_id"])
    for cid in std_matches:
        all_compound_ids.add(cid)

    # ── 构建候选列表，附加属性 ──
    candidates = []
    for compound_id in all_compound_ids:
        candidate = {
            "compound_id": compound_id,
            "activity": activity_data.get(compound_id, "未在 act_br 中找到"),
            "_matched_kw_list": [],
            "matched_keyword": "",
        }

        # 附加标准化活性数据
        if compound_id in std_matches:
            candidate["std_activities"] = std_matches[compound_id]
        else:
            candidate["std_activities"] = []

        # 附加计算属性
        if prop_data and compound_id in prop_data:
            candidate["properties"] = prop_data[compound_id]
        else:
            candidate["properties"] = {}

        # 查找匹配的关键词
        matched_kws = []
        activity_lower = candidate["activity"].lower()
        for kw in keywords:
            if kw.lower() in activity_lower:
                matched_kws.append(kw)

        for sa in candidate["std_activities"]:
            target_lower = sa["target_name"].lower()
            assay_lower = sa.get("assay_description", "").lower()
            for kw in keywords:
                kwl = kw.lower()
                if kwl in target_lower or kwl in assay_lower:
                    if kw not in matched_kws:
                        matched_kws.append(kw)

        candidate["_matched_kw_list"] = matched_kws
        candidate["matched_keyword"] = ", ".join(matched_kws[:5])

        candidates.append(candidate)

    print(f"   共合并得到 {len(candidates)} 个候选化合物")

    # ── 预计算 Lipinski（_score_candidate 需要它）──
    _precompute_lipinski(candidates)

    # ── 五维度加权评分排序 ──
    for c in candidates:
        c["_score"] = _score_candidate(c, kw_meta)

    candidates.sort(key=lambda c: c["_score"], reverse=True)

    # ── 输出得分分布 ──
    top_scores = [c["_score"] for c in candidates[:30]]
    if top_scores:
        print(f"   Top-30 评分范围: {max(top_scores):.1f} ~ {min(top_scores):.1f}"
              f" (中位: {top_scores[len(top_scores)//2]:.1f})")

    return candidates[:30]


def _precompute_lipinski(candidates: list):
    """预处理 Lipinski 违规数（不分组，只标记到每个候选上）"""
    for c in candidates:
        props = c.get("properties", {})
        violations = []
        count = 0

        checks = [
            ("molecular_weight", 500),
            ("alogp", 5),
            ("hba", 10),
            ("hbd", 5),
        ]

        for field, limit in checks:
            raw = props.get(field, "")
            try:
                val = float(raw)
            except (ValueError, TypeError):
                val = 0.0
            if val > limit:
                count += 1
                violations.append(f"{field}={val:.1f}(>{limit})")

        c["lipinski_violations"] = count
        c["lipinski_detail"] = "; ".join(violations) if violations else "全部达标"


# ═══════════════════════════════════════════════════════════════
#  Lipinski 分组（供 main.py 和 prompts.py 使用）
# ═══════════════════════════════════════════════════════════════

def classify_lipinski(candidates: list) -> tuple:
    """
    对候选化合物按 Lipinski 五规则分类。

    0-1 项违规 → 符合类药五规则（compliant）
    ≥2 项违规 → 突破五规则（non_compliant，海洋 NPs 常见）

    返回：(compliant, non_compliant)
    """
    compliant = []
    non_compliant = []

    for c in candidates:
        v = c.get("lipinski_violations", 0)
        if v <= 1:
            compliant.append(c)
        else:
            non_compliant.append(c)

    return compliant, non_compliant
