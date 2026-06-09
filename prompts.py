# PharmaSea 提示词模板


def get_target_search_prompt(disease_name: str) -> str:
    """将疾病名称翻译为英文，用于 UniProt 搜索"""
    return f"""你是一个生物医学助手。请将以下疾病名称翻译为英文，只输出英文名称，不要任何解释。

疾病：{disease_name}

英文名："""


def _format_candidate(c: dict, i: int) -> str:
    """格式化单个候选化合物"""
    lines = [f"\n{i+1}. **{c['compound_id']}**"]

    # 活性描述
    activity = c.get('activity', '未知')
    lines.append(f"   活性: {activity[:200]}")

    # 理化性质一行
    props = c.get('properties', {})
    v = c.get('lipinski_violations', None)
    if props:
        try:
            mw = f"{float(props.get('molecular_weight', 0) or 0):.1f}"
        except (ValueError, TypeError):
            mw = '?'
        try:
            logp = f"{float(props.get('alogp', 0) or 0):.1f}"
        except (ValueError, TypeError):
            logp = '?'
        try:
            qed = f"{float(props.get('qed_weighted', 0) or 0):.2f}"
        except (ValueError, TypeError):
            qed = '?'
        hepato = props.get('hepatotoxicity', '')
        mf = props.get('molecular_formula', '')

        lip_str = ""
        if v is not None:
            if v == 0:
                lip_str = "Lipinski 全部达标"
            elif v == 1:
                lip_str = f"Lipinski 违规{v}项 ({c.get('lipinski_detail','')})"
            else:
                lip_str = f"Lipinski 违规{v}项 ({c.get('lipinski_detail','')})"

        lines.append(
            f"   分子式: {mf} | MW={mw} | LogP={logp} | QED={qed}"
            f" | 肝毒性={hepato} | {lip_str}"
        )

    # 定量活性数据（取前 5 条，优先蛋白靶点）
    std_acts = c.get('std_activities', [])
    if std_acts:
        protein_acts = [sa for sa in std_acts if sa.get('target_type') == 'SINGLE PROTEIN']
        cell_acts = [sa for sa in std_acts if sa.get('target_type') == 'CELL-LINE']
        other_acts = [sa for sa in std_acts
                      if sa.get('target_type') not in ('SINGLE PROTEIN', 'CELL-LINE')]
        top_acts = (protein_acts + cell_acts + other_acts)[:5]

        lines.append(f"   定量实验 ({len(std_acts)} 条, 展示前{len(top_acts)}):")
        for sa in top_acts:
            at = sa.get('activity_type', '')
            val = sa.get('value', '')
            unit = sa.get('unit', '')
            tname = sa.get('target_name', '')
            ttype = sa.get('target_type', '')
            lines.append(
                f"     · {tname} ({ttype}) | {at} = {val} {unit}"
            )

    # PubChem
    pubchem_cid = c.get('pubchem_cid', '')
    if pubchem_cid and pubchem_cid != '未找到':
        lines.append(f"   PubChem CID: {pubchem_cid}")
        pubchem_assays = c.get('pubchem_assays', [])
        if pubchem_assays:
            lines.append(f"   PubChem 实验 ({len(pubchem_assays)} 条, 展示前3):")
            for pa in pubchem_assays[:3]:
                lines.append(
                    f"     · AID:{pa.get('aid','')} | "
                    f"{pa.get('name','')[:120]} | {pa.get('outcome','')}"
                )

        pubchem_pmids = c.get('pubchem_pmids', [])
        if pubchem_pmids:
            lines.append(
                f"   📄 PubChem 关联文献 PMID: {', '.join(str(p) for p in pubchem_pmids[:8])}"
            )

    return "\n".join(lines)


def get_analysis_prompt(disease: str, targets: list, candidates: list) -> str:
    """综合分析候选海洋天然产物与疾病靶点的匹配度"""

    # ── 靶点：一行一个，含疾病关联和 PMID ──
    targets_lines = []
    for t in targets[:10]:
        gene = t.get('gene', '')
        name = t['name'][:70]
        uid = t.get('id', '')

        # 疾病关联
        dc = t.get('disease_comment', [])
        disease_names = [d.get('disease_name', '') for d in dc[:2] if d.get('disease_name')]
        disease_str = f"  ← {', '.join(disease_names)}" if disease_names else ""

        # 证据 PMID
        pmids = t.get('pmids', [])
        pmid_str = f"  [PMID: {', '.join(pmids[:5])}]" if pmids else ""

        func = t.get('function', '')
        func_str = f"  ({func[:100]})" if func else ""

        targets_lines.append(
            f"- **{gene}** | {name} | {uid}{disease_str}{func_str}{pmid_str}"
        )
    targets_text = "\n".join(targets_lines)

    # ── 候选：A/B 组 ──
    compliant = [c for c in candidates if c.get("lipinski_violations", 99) <= 1]
    non_compliant = [c for c in candidates if c.get("lipinski_violations", 99) >= 2]

    sections = []

    if compliant:
        text = (
            f"\n### A 组：类药候选（Lipinski 0-1 违规，共 {len(compliant)} 个）\n"
        )
        for i, c in enumerate(compliant[:6]):
            text += _format_candidate(c, i)
        sections.append(text)

    if non_compliant:
        text = (
            f"\n### B 组：海洋特色 bRo5 候选（Lipinski ≥2 违规，共 {len(non_compliant)} 个）\n"
            f"（高MW/高LogP 是海洋天然产物结构共性，不代表不可开发。"
            f"参考：紫杉醇、环孢素 A、艾日布林均为 bRo5 药物。）\n"
        )
        for i, c in enumerate(non_compliant[:4]):
            text += _format_candidate(c, i)
        sections.append(text)

    candidates_text = "\n".join(sections)

    return f"""你是海洋药物化学专家。请针对 **{disease}** 分析以下数据。

【疾病靶点（UniProt Swiss-Prot，含疾病关联和支撑文献 PMID）】
{targets_text}

【候选海洋天然产物（CMNPD + PubChem 数据）】
{candidates_text}

请输出分析报告（中文，精炼）：

## 1. 匹配分析
哪些候选与靶点关联最强？定量活性（IC50/GI50）是否达到 nM 级？A/B 组活性差异如何？理化性质是否符合药物开发预期？引用具体的活性值和靶点名称。

## 2. 作用机制与研究阶段
候选物可能的作用机制（结合靶点生物学功能推断）。判断当前研究阶段：NCI 60 cell line = 体外筛选；SINGLE PROTEIN + IC50/Ki = 靶点验证；存不存在体内数据？

## 3. 推荐排序
最有潜力的 2-3 个候选，各附一句核心理由和一句风险提示。B 组候选若入选须说明 bRo5 可接受的原因。推荐时引用支撑数据的 PMID（靶点疾病关联 PMID 或 PubChem 文献 PMID）。"""
