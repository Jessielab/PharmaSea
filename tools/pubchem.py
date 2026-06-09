# PubChem API 模块：查询化合物详细生物活性数据及文献

import requests
import time


def search_compound_by_name(compound_name: str) -> dict:
    """通过名称搜索 PubChem 化合物"""
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{compound_name}/JSON"
    try:
        resp = requests.get(url, timeout=10)
        if resp.status_code == 200:
            data = resp.json()
            cid = data.get("PC_Compounds", [{}])[0].get("id", {}).get("id", {}).get("cid", "")
            return {"cid": str(cid), "name": compound_name}
    except Exception:
        pass
    return {"cid": "", "name": compound_name}


def search_compound_by_inchi_key(inchi_key: str) -> dict:
    """通过 InChIKey 精确搜索 PubChem 化合物"""
    if not inchi_key:
        return {"cid": "", "inchi_key": inchi_key}
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{inchi_key}/JSON"
    try:
        resp = requests.get(url, timeout=10)
        if resp.status_code == 200:
            data = resp.json()
            cid = data.get("PC_Compounds", [{}])[0].get("id", {}).get("id", {}).get("cid", "")
            return {"cid": str(cid), "inchi_key": inchi_key}
    except Exception:
        pass
    return {"cid": "", "inchi_key": inchi_key}


def get_pubchem_pmids(cid: str, max_pmids: int = 10) -> list:
    """
    获取化合物在 PubChem 中关联的 PubMed 文献 ID 列表
    返回: [int, ...]
    """
    if not cid:
        return []

    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/xrefs/PubMedID/JSON"
    try:
        resp = requests.get(url, timeout=10)
        if resp.status_code != 200:
            return []

        data = resp.json()
        info_list = data.get("InformationList", {}).get("Information", [])
        if not info_list:
            return []

        # PMIDs 以列表形式存储在第一个条目中
        pmids_raw = info_list[0].get("PubMedID", [])
        return [int(p) for p in pmids_raw[:max_pmids] if p]

    except Exception:
        return []


def get_assay_summary(cid: str) -> list:
    """查询化合物的 PubChem 生物实验摘要"""
    if not cid:
        return []

    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON"
    try:
        resp = requests.get(url, timeout=15)
        if resp.status_code != 200:
            return []

        data = resp.json()
        table = data.get("Table", {})
        columns = table.get("Columns", {}).get("Column", [])
        rows = table.get("Row", [])

        col_index = {}
        for i, col_name in enumerate(columns):
            col_lower = col_name.lower()
            if "aid" in col_lower:
                col_index["aid"] = i
            elif "name" in col_lower:
                col_index["name"] = i
            elif "outcome" in col_lower or "activity" in col_lower:
                col_index["outcome"] = i

        results = []
        for row in rows[:15]:
            cells = row.get("Cell", [])
            if not isinstance(cells, list) or len(cells) == 0:
                continue

            aid = str(cells[col_index["aid"]]) if "aid" in col_index and col_index["aid"] < len(cells) else ""
            name = str(cells[col_index["name"]]) if "name" in col_index and col_index["name"] < len(cells) else ""
            outcome = str(cells[col_index["outcome"]]) if "outcome" in col_index and col_index["outcome"] < len(cells) else ""

            results.append({
                "aid": aid,
                "name": name[:150],
                "outcome": outcome,
            })

        return results

    except Exception:
        return []


def get_bioactivity_for_target(cid: str, target_gene: str) -> list:
    """查询化合物对特定靶点的 PubChem 生物活性数据"""
    if not cid or not target_gene:
        return []

    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assays/JSON"
        f"?target={target_gene}"
    )
    try:
        resp = requests.get(url, timeout=15)
        if resp.status_code != 200:
            return []

        data = resp.json()
        assays = data.get("Table", {}).get("Row", [])

        results = []
        for assay in assays[:10]:
            cells = assay.get("Cell", [])
            if not isinstance(cells, list) or len(cells) < 3:
                continue
            results.append({
                "aid": str(cells[0]) if len(cells) > 0 else "",
                "assay_name": str(cells[1])[:120] if len(cells) > 1 else "",
                "activity": str(cells[2]) if len(cells) > 2 else "",
                "target": target_gene,
            })
        return results

    except Exception:
        return []


def enrich_candidates(candidates: list, targets: list,
                      prop_data: dict = None) -> list:
    """
    用 PubChem 数据增强候选化合物信息：
    1. InChIKey 精确匹配 PubChem CID（优先）
    2. 回退到名称搜索
    3. 获取 PubChem 实验摘要
    4. 查询靶点特异性活性
    5. 获取关联 PubMed 文献
    """
    enriched = []
    target_genes = [t.get("gene", "") for t in targets if t.get("gene")]

    print(f"   [PubChem] 正在查询 {len(candidates)} 个候选化合物的详细信息...")

    for i, candidate in enumerate(candidates):
        compound_id = candidate.get("compound_id", "")
        cid = ""
        match_method = ""

        # ── InChIKey 精确匹配 ──
        if prop_data and compound_id in prop_data:
            inchi_key = prop_data[compound_id].get("standard_inchi_key", "")
            if inchi_key:
                result = search_compound_by_inchi_key(inchi_key)
                cid = result.get("cid", "")
                if cid:
                    match_method = "InChIKey"

        # ── 回退：名称搜索 ──
        if not cid:
            result = search_compound_by_name(compound_id)
            cid = result.get("cid", "")
            if cid:
                match_method = "name"

        # ── 获取数据 ──
        assay_summary = get_assay_summary(cid)

        target_activities = []
        for gene in target_genes[:3]:
            activities = get_bioactivity_for_target(cid, gene)
            if activities:
                target_activities.extend(activities)

        # ── 获取关联文献 PMID ──
        pmids = get_pubchem_pmids(cid, max_pmids=10)

        enriched.append({
            **candidate,
            "pubchem_cid": cid if cid else "未找到",
            "pubchem_match": match_method,
            "pubchem_assays": assay_summary,
            "pubchem_target_activities": target_activities,
            "pubchem_pmids": pmids,
        })

        if (i + 1) % 5 == 0:
            print(f"      已查询 {i+1}/{len(candidates)}...")

        time.sleep(0.3)

    return enriched
