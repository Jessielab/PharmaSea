# UniProt API 模块：查询疾病相关蛋白质靶点

import requests
import config


def search_disease_targets(disease_name: str,
                           size: int = None,
                           strict: bool = True) -> list:
    """
    在 UniProt 中搜索疾病相关的人类蛋白质靶点。

    改进点：
    - reviewed:true   → 仅 Swiss-Prot 人工审阅条目，过滤 TrEMBL 自动注释
    - cc_disease       → 提取策划的疾病关联注释 + 证据 PMID
    - cc_function      → 提取功能描述
    - annotation_score → 返回标注质量评分

    返回：
        [{name, gene, id, score, disease_comment, function, pmids}, ...]
    """
    if size is None:
        size = config.UNIPROT_SIZE

    headers = {"Accept": "application/json"}

    queries = []
    if strict:
        queries.append((
            "strict",
            f"({disease_name}) AND organism_id:9606 AND reviewed:true"
        ))
    queries.append((
        "loose",
        f"({disease_name}) AND organism_id:9606"
    ))

    for mode, query in queries:
        params = {
            "query": query,
            "size": size,
            "format": "json",
        }

        try:
            resp = requests.get(config.UNIPROT_API, params=params,
                                headers=headers, timeout=20)
            resp.raise_for_status()
            data = resp.json()

            results = _parse_entries(data.get("results", []))

            if mode == "strict":
                total = int(resp.headers.get("x-total-results", 0))
                print(f"   [UniProt] 严格模式 (Swiss-Prot): {total} 个靶点, "
                      f"返回前 {len(results)} 个")
            else:
                print(f"   [UniProt] 宽松回退模式: 返回 {len(results)} 个靶点")

            if results:
                return results

        except requests.exceptions.Timeout:
            if mode == "strict":
                print("   ⚠️ UniProt 严格查询超时，尝试宽松查询...")
                continue
            print("   ⚠️ UniProt API 请求超时")
            return []
        except Exception as e:
            if mode == "strict":
                print(f"   ⚠️ UniProt 查询出错 ({e})，尝试宽松查询...")
                continue
            print(f"   ⚠️ UniProt API 查询出错: {e}")
            return []

    return []


def _parse_entries(entries: list) -> list:
    """解析 UniProt API 返回的条目列表"""
    results = []

    for entry in entries:
        # ── 蛋白质名称 ──
        protein_name = ""
        pd = entry.get("proteinDescription", {})
        recommended = pd.get("recommendedName", {})
        protein_name = recommended.get("fullName", {}).get("value", "")
        if not protein_name:
            for sn in pd.get("submissionNames", []):
                protein_name = sn.get("fullName", {}).get("value", "")
                if protein_name:
                    break
        if not protein_name:
            protein_name = "未知"

        # ── 基因名 ──
        gene_name = ""
        for gene in entry.get("genes", []):
            gene_name = gene.get("geneName", {}).get("value", "")
            if gene_name:
                break

        # ── 疾病注释 + 证据 PMID ──
        disease_comments = []
        all_pmids = set()

        for comment in entry.get("comments", []):
            if comment.get("commentType") == "DISEASE":
                d = comment.get("disease", {})
                if not d:
                    continue
                dname = d.get("diseaseId", "")
                dacc = d.get("diseaseAccession", "")
                desc = d.get("description", "")

                # 提取证据 PMID
                pmids = []
                for ev in d.get("evidences", []):
                    if ev.get("source") == "PubMed":
                        pid = ev.get("id", "")
                        if pid:
                            pmids.append(pid)
                            all_pmids.add(pid)

                if dname:
                    disease_comments.append({
                        "disease_id": dacc,
                        "disease_name": dname,
                        "description": desc[:200] if desc else "",
                        "pmids": pmids,
                    })

        # 只取与当前搜索最相关的疾病注释（优先第一个）
        disease_comments = disease_comments[:3]

        # ── 功能注释 ──
        function_text = ""
        for comment in entry.get("comments", []):
            if comment.get("commentType") == "FUNCTION":
                for text_block in comment.get("texts", []):
                    function_text += text_block.get("value", "") + " "
                break
        function_text = function_text.strip()[:300]

        score = entry.get("annotationScore", 0.0)

        results.append({
            "name": protein_name,
            "gene": gene_name,
            "id": entry.get("primaryAccession", ""),
            "score": score,
            "disease_comment": disease_comments,
            "function": function_text,
            "pmids": sorted(all_pmids)[:10],  # 去重后最多10篇证据文献
        })

    return results
