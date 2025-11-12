#!/usr/bin/env python3
"""扩展基因集并运行富集

- 读取已有 gene_lists（enrich_results/gene_lists/*.txt）作为基底
- 读取 interactions.csv 的 source/target 并按 cancer_type 聚合伙伴
- 清洗基因名（使用 go_kegg_enrichment.clean_gene_symbol）并合并
- 保存扩展后的基因列表到 enrich_results/gene_lists_expanded/
- 调用 go_kegg_enrichment.run_enrichment 对扩展基因集执行富集（如果 gseapy 可用）
"""
import os
import glob
from collections import defaultdict

# 导入项目中的清洗函数与 run_enrichment
import importlib.util
spec = importlib.util.spec_from_file_location('goke', os.path.join(os.path.dirname(__file__), '..', 'go_kegg_enrichment.py'))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
# clean_gene_symbol, run_enrichment
clean_gene_symbol = getattr(mod, 'clean_gene_symbol')
run_enrichment = getattr(mod, 'run_enrichment')

INTERACTIONS = os.path.join(os.path.dirname(__file__), '..', 'interactions.csv')
EXISTING_DIR = os.path.join(os.path.dirname(__file__), '..', 'enrich_results', 'gene_lists')
OUT_DIR = os.path.join(os.path.dirname(__file__), '..', 'enrich_results', 'gene_lists_expanded')

os.makedirs(OUT_DIR, exist_ok=True)

# 1) 读取已有基因列表
genes_by_cancer = defaultdict(set)
for path in glob.glob(os.path.join(EXISTING_DIR, '*.txt')):
    cancer = os.path.splitext(os.path.basename(path))[0].replace('_', ' ')
    try:
        with open(path, encoding='utf-8') as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                g = clean_gene_symbol(s)
                if g and len(g) <= 20 and any(c.isalpha() for c in g):
                    genes_by_cancer[cancer].add(g)
    except Exception:
        continue

# helper: 更严格的基因符号判断，减少英语单词等噪声
STOPWORDS = set([
    'GENE','TUMOR','TUMOUR','EXPRESSION','FREQUENTLY','THEIR','THESE','THOSE','HAVE','NOT','ARE',
    'USING','WERE','BEEN','REGION','CONTACT','FUNCTION','MUTATIONS','MUTATIONS','PROTEIN','ACTIVATING',
    'INACTIVATING','INCREASE','INHERITED','ORIGINAL','OTHER','WHETHER','RECURRENT','SIX','THREE'
])

def is_valid_symbol(g):
    if not g:
        return False
    # 2-8 个字符（多数基因符号在此范围），全部为大写字母/数字/连字符
    if len(g) < 2 or len(g) > 8:
        return False
    if not all(ch.isalnum() or ch == '-' or ch == '_' for ch in g):
        return False
    if g in STOPWORDS:
        return False
    # 必须包含字母
    if not any(ch.isalpha() for ch in g):
        return False
    return True

# 2) 读取 interactions.csv 并按 cancer_type 收集 source/target
if os.path.exists(INTERACTIONS):
    import csv
    with open(INTERACTIONS, encoding='utf-8') as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            cancer = row.get('cancer_type') or row.get('cancer') or 'Unknown'
            # 标准化癌种名以与现有文件匹配
            cancer = str(cancer).strip()
            for col in ('source', 'target'):
                val = row.get(col)
                if not val:
                    continue
                g = clean_gene_symbol(val)
                if g and is_valid_symbol(g):
                    genes_by_cancer[cancer].add(g)

# 3) 保存扩展后的基因列表
counts = {}
for cancer, genes in sorted(genes_by_cancer.items()):
    fname = os.path.join(OUT_DIR, f"{cancer.replace(' ', '_')}.txt")
    try:
        with open(fname, 'w', encoding='utf-8') as fh:
            for g in sorted(genes):
                fh.write(g + '\n')
        counts[cancer] = len(genes)
    except Exception:
        counts[cancer] = None

print(f"Saved {len([c for c in counts if counts[c] is not None])} expanded gene lists to {OUT_DIR}")
# 打印小基因集
small = [ (c,counts[c]) for c in counts if isinstance(counts[c], int) and counts[c] < 5 ]
if small:
    print('Cancer lists with <5 genes after expansion:')
    for c,n in small:
        print(f" - {c}: {n}")

# 4) 询问是否运行富集；本脚本默认执行富集
print('\nRunning enrichment on expanded gene sets (this may use gseapy)...')
# 将 default dict 转为普通 dict，键为文件名形式以兼容 run_enrichment 的 sanitize
genes_dict = { c: sorted(list(gs)) for c, gs in genes_by_cancer.items() }
all_results = run_enrichment(genes_dict)
print('\nEnrichment run complete. Check enrich_results for outputs.')
