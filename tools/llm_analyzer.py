# 大模型分析模块

import requests
import config
from prompts import get_target_search_prompt, get_analysis_prompt


def translate_disease(api_key: str, disease_cn: str) -> str:
    """用大模型将中文疾病名翻译为英文，用于 UniProt 搜索"""
    prompt = get_target_search_prompt(disease_cn)
    headers = {
        "Authorization": f"Bearer {api_key}",
        "Content-Type": "application/json"
    }
    payload = {
        "model": config.LLM_MODEL,
        "messages": [{"role": "user", "content": prompt}],
        "temperature": 0.1
    }
    try:
        resp = requests.post(config.LLM_API, headers=headers, json=payload, timeout=10)
        return resp.json()["choices"][0]["message"]["content"].strip()
    except Exception:
        return disease_cn   # 翻译失败，回退到中文


def analyze(api_key: str, disease: str, targets: list, candidates: list) -> str:
    """
    调用大模型对候选化合物进行综合分析
    """
    prompt = get_analysis_prompt(disease, targets, candidates)

    headers = {
        "Authorization": f"Bearer {api_key}",
        "Content-Type": "application/json"
    }
    payload = {
        "model": config.LLM_MODEL,
        "messages": [{"role": "user", "content": prompt}],
        "temperature": config.LLM_TEMPERATURE
    }

    try:
        resp = requests.post(config.LLM_API, headers=headers, json=payload, timeout=90)
        if resp.status_code != 200:
            return f"大模型 API 返回错误: {resp.status_code} {resp.text[:200]}"
        return resp.json()["choices"][0]["message"]["content"]
    except requests.exceptions.Timeout:
        return "大模型分析超时（90s）。提示词较长，请检查网络或 API 状态。"
    except Exception as e:
        return f"大模型分析出错: {e}"
