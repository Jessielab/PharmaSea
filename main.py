"""
PharmaSea —— 海洋天然产物-药物靶点匹配Agent
主循环入口
"""

import os
from dotenv import load_dotenv
from tools.uniprot import search_disease_targets
from tools.cmnpd import (
    load_activity_data,
    load_std_activity_data,
    load_calc_prop_data,
)
from tools.matcher import match, classify_lipinski
from tools.pubchem import enrich_candidates
from tools.llm_analyzer import translate_disease, analyze

load_dotenv()


def main():
    api_key = os.getenv("API_KEY")
    if not api_key:
        print(" 未找到 API_KEY，请在 .env 文件中设置。")
        return

    print("=" * 60)
    print("🌊 PharmaSea —— 海洋天然产物-药物靶点匹配Agent")
    print("=" * 60)
    print()

    disease_cn = input("请输入疾病名称（如：胰腺癌、阿尔茨海默病）: ").strip()
    if not disease_cn:
        print("输入不能为空。")
        return

    # ─── 步骤1：翻译疾病名 ───
    print(f"\n [翻译] 正在翻译疾病名称...")
    disease_en = translate_disease(api_key, disease_cn)
    print(f"   {disease_cn} → {disease_en}")

    # ─── 步骤2：查询靶点 ───
    print(f"\n [Sensor 1] 正在查询 UniProt 疾病靶点...")
    targets = search_disease_targets(disease_en)
    if not targets:
        print("    未找到相关靶点，请尝试其他疾病名称。")
        return
    print(f"    找到 {len(targets)} 个潜在靶点（Swiss-Prot 已审阅，按相关性排序）：")
    for i, t in enumerate(targets[:5]):
        score = t.get('score', '')
        # 疾病关联
        dc_names = []
        if t.get('disease_comment'):
            dc_names = [d['disease_name'][:40] for d in t['disease_comment'][:2]]
        disease_str = " ← " + ", ".join(dc_names) if dc_names else ""
        # 证据文献数
        pmid_count = len(t.get('pmids', []))
        pmid_str = f" [{pmid_count}篇证据文献]" if pmid_count else ""

        print(f"      {i+1}. {t['name'][:55]}（{t['gene']}）评分={score}{disease_str}{pmid_str}")

    # ─── 步骤3：加载海洋天然产物数据（三张表） ───
    print(f"\n [Sensor 2] 正在加载 CMNPD 海洋天然产物数据...")
    activity_data = load_activity_data()
    print(f"   act_br 简要活性：{len(activity_data)} 种化合物")

    print(f"   act_std 标准化实验数据：正在加载...")
    std_data = load_std_activity_data()
    print(f"   act_std 标准化实验：{len(std_data)} 条定量活性记录")

    print(f"   calc_prop 计算属性：正在加载...")
    prop_data = load_calc_prop_data()
    print(f"   calc_prop 理化性质：{len(prop_data)} 种化合物")

    # ─── 步骤4：匹配 ───
    print(f"\n [匹配引擎] 正在筛选候选化合物...")
    candidates = match(activity_data, targets, std_data, prop_data)
    if not candidates:
        print("    未找到匹配的候选化合物。")
        return

    # ─── 步骤5：PubChem 增强 ───
    print(f"\n [Sensor 3] 正在查询 PubChem 生物活性数据及文献...")
    candidates = enrich_candidates(candidates, targets, prop_data)
    print(f"    PubChem 增强完成")

    # ─── 步骤5.5：Lipinski 五规则分类 ───
    compliant, non_compliant = classify_lipinski(candidates)
    print(f"\n [Lipinski 五规则] 分类结果：")
    print(f"   符合类药规则（0-1 项违规）：{len(compliant)} 个")
    print(f"   突破五规则（≥2 项违规）：{len(non_compliant)} 个 — 海洋特色 bRo5 化合物")

    # ─── 步骤6：大模型分析 ───
    print(f"\n [Actuator] 正在调用大模型综合分析...")
    print(f"   (提示词包含靶点证据文献、CMNPD实验数据、PubChem文献，prompt长度较大)")
    result = analyze(api_key, disease_cn, targets, candidates)

    # ─── 输出报告 ───
    print(f"\n{'=' * 60}")
    print(f" PharmaSea 分析报告")
    print(f"{'=' * 60}")
    print(f"疾病：{disease_cn} ({disease_en})")
    print(f"找到靶点：{len(targets)} 个（UniProt Swiss-Prot）")
    print(f"候选海洋天然产物：{len(candidates)} 个")
    print(f"  ├─ Lipinski合规（类药）：{len(compliant)} 个")
    print(f"  └─ 突破五规则（海洋特色）：{len(non_compliant)} 个")
    print(f"{'=' * 60}")
    print(result)
    print(f"{'=' * 60}")

    # ─── 证据汇总 ───
    total_uniprot_pmids = set()
    for t in targets:
        for pmid in t.get('pmids', []):
            total_uniprot_pmids.add(pmid)
    total_pubchem_pmids = set()
    for c in candidates:
        for pmid in c.get('pubchem_pmids', []):
            total_pubchem_pmids.add(pmid)

    print(f"\n 证据文献统计:")
    print(f"   UniProt 靶点证据文献: {len(total_uniprot_pmids)} 篇 (去重)")
    print(f"   PubChem 化合物关联文献: {len(total_pubchem_pmids)} 篇 (去重)")
    print(f"   可通过 https://pubmed.ncbi.nlm.nih.gov/PMID 查看全文")

    print("\n 分析完成。")


if __name__ == "__main__":
    main()
