# PharmaSea 全局配置

# API 端点
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
LLM_API = "https://api.deepseek.com/v1/chat/completions"

# 本地数据文件
ACT_BR_FILE = "CMNPD_1.0_act_br.tsv"
CALC_PROP_FILE = "CMNPD_1.0_calc_prop.tsv"
ACT_STD_FILE = "CMNPD_1.0_act_std.tsv"

# 模型参数
LLM_MODEL = "deepseek-chat"
LLM_TEMPERATURE = 0.3

# 候选阈值
TOP_CANDIDATES = 10  # 最终输出前N个最佳匹配
UNIPROT_SIZE = 25     # UniProt 靶点查询上限