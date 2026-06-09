# CMNPD 本地数据查询模块

import os
import csv


def _get_data_dir():
    """获取数据文件所在目录（项目根目录）"""
    return os.path.dirname(os.path.dirname(__file__))


def load_activity_data(activity_file: str = "CMNPD_1.0_act_br.tsv") -> dict:
    """
    加载生物活性数据
    返回：{COMPOUND_ID: BIOACTIVITY_IN_BRIEF}
    """
    filepath = os.path.join(_get_data_dir(), activity_file)
    data = {}
    
    try:
        with open(filepath, "r", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                compound_id = row.get("COMPOUND_ID", "").strip()
                activity = row.get("BIOACTIVITY_IN_BRIEF", "").strip()
                if compound_id and activity:
                    data[compound_id] = activity
    except FileNotFoundError:
        print(f"   ⚠️ 未找到活性数据文件: {filepath}")
    except Exception as e:
        print(f"   ⚠️ 读取活性数据出错: {e}")
    
    return data


def search_by_activity(activity_data: dict, keywords: list) -> list:
    """
    根据关键词筛选具有相关活性的化合物
    返回：[{"compound_id": ..., "activity": ...}, ...]
    """
    results = []
    
    for compound_id, activity in activity_data.items():
        activity_lower = activity.lower()
        for kw in keywords:
            if kw.lower() in activity_lower:
                results.append({
                    "compound_id": compound_id,
                    "activity": activity,
                    "matched_keyword": kw
                })
                break  # 一个化合物只匹配一次
    
    return results


def get_compound_info(compound_id: str, prop_data: dict = None,
                      prop_file: str = "CMNPD_1.0_calc_prop.tsv") -> dict:
    """
    获取单个化合物的详细信息
    优先使用预加载的 prop_data（性能更好），否则回退到文件读取
    """
    if prop_data:
        return prop_data.get(compound_id, {})

    filepath = os.path.join(_get_data_dir(), prop_file)

    try:
        with open(filepath, "r", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                if row.get("COMPOUND_ID", "").strip() == compound_id:
                    return row
    except FileNotFoundError:
        pass
    except Exception as e:
        print(f"   ⚠️ 读取化合物信息出错: {e}")

    return {}


def load_calc_prop_data(prop_file: str = "CMNPD_1.0_calc_prop.tsv") -> dict:
    """
    加载全部化合物计算属性
    返回：{COMPOUND_ID: {MOLECULAR_WEIGHT, ALOGP, HBA, HBD, SMILES, STANDARD_INCHI_KEY, ...}, ...}
    """
    filepath = os.path.join(_get_data_dir(), prop_file)
    data = {}

    try:
        with open(filepath, "r", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                compound_id = row.get("COMPOUND_ID", "").strip()
                if compound_id:
                    data[compound_id] = {
                        "molecular_formula": row.get("MOLECULAR_FORMULA", ""),
                        "molecular_weight": row.get("MOLECULAR_WEIGHT", ""),
                        "alogp": row.get("ALOGP", ""),
                        "hba": row.get("HBA", ""),
                        "hbd": row.get("HBD", ""),
                        "polar_surface_area": row.get("POLAR_SURFACE_AREA", ""),
                        "aromatic_rings": row.get("AROMATIC_RINGS", ""),
                        "qed_weighted": row.get("QED_WEIGHTED", ""),
                        "bbb_penetration": row.get("BLOOD_BRAIN_BARRIER_PENETRATION", ""),
                        "hia_level": row.get("HUMAN_INTESTINAL_ABSORPTION_LEVEL", ""),
                        "aqueous_solubility": row.get("AQUEOUS_SOLUBILITY", ""),
                        "hepatotoxicity": row.get("HEPATOTOXICITY_MODEL", ""),
                        "smiles": row.get("SMILES", ""),
                        "standard_inchi": row.get("STANDARD_INCHI", ""),
                        "standard_inchi_key": row.get("STANDARD_INCHI_KEY", ""),
                    }
    except FileNotFoundError:
        print(f"   ⚠️ 未找到计算属性文件: {filepath}")
    except Exception as e:
        print(f"   ⚠️ 读取计算属性出错: {e}")

    return data


def load_std_activity_data(activity_file: str = "CMNPD_1.0_act_std.tsv") -> list:
    """
    加载标准化实验活性数据
    返回：[{compound_id, target_name, target_type, activity_type, relation, value, unit, assay_description}, ...]
    """
    filepath = os.path.join(_get_data_dir(), activity_file)
    rows = []

    try:
        with open(filepath, "r", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                rows.append({
                    "compound_id": row.get("COMPOUND_ID", "").strip(),
                    "target_name": row.get("TARGET_NAME", "").strip(),
                    "target_type": row.get("TARGET_TYPE", "").strip(),
                    "target_organism": row.get("TARGET_ORGANISM", "").strip(),
                    "activity_type": row.get("ACTIVITY_TYPE", "").strip(),
                    "relation": row.get("RELATION", "").strip(),
                    "value": row.get("VALUE", "").strip(),
                    "unit": row.get("UNIT", "").strip(),
                    "assay_description": row.get("ASSAY_DESCRIPTION", "").strip(),
                })
    except FileNotFoundError:
        print(f"   ⚠️ 未找到标准化活性文件: {filepath}")
    except Exception as e:
        print(f"   ⚠️ 读取标准化活性数据出错: {e}")

    return rows


def search_by_std_activity(std_data: list, keywords: list) -> dict:
    """
    在标准化实验数据中搜索与关键词匹配的活性记录
    返回：{COMPOUND_ID: [匹配的活性记录列表], ...}
    """
    results = {}

    for row in std_data:
        target_name_lower = row["target_name"].lower()
        assay_lower = row["assay_description"].lower()

        for kw in keywords:
            kw_lower = kw.lower()
            if kw_lower in target_name_lower or kw_lower in assay_lower:
                compound_id = row["compound_id"]
                if compound_id not in results:
                    results[compound_id] = []
                results[compound_id].append(row)
                break  # 每行只匹配一次

    return results