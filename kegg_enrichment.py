#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
KEGG-only 批量富集脚本（合并并替代 go_kegg_enrichment.py + expand script）

功能：
- 从 interactions.csv, mutations.csv, 以及 pancancer_data/*.csv 中按癌种聚合基因
- 将 interactions 中的 source/target 伙伴合并以扩展基因集
- 清洗与过滤基因符号（去除常见英文噪声、长度与字符规则）
- 保存扩展后的基因列表到 enrich_results/gene_lists_expanded/
- 仅对 KEGG_2019_Human 执行 Enrichr（使用 gseapy），包含对 description 参数的兼容回退
- 在 gseapy 不可用或 KEGG 库不可用时，优雅退出并仅保留基因列表

用法：
    python kegg_enrichment.py [--no-enrich]

"""

import os
import re
import sys
import math
import argparse
from collections import defaultdict

import pandas as pd
import numpy as np

# 确保本地缓存目录，避免写入系统 AppData
DEFAULT_LOCALAPPDATA = os.path.abspath(os.path.join(os.getcwd(), '.local_appdata'))
os.environ.setdefault('LOCALAPPDATA', DEFAULT_LOCALAPPDATA)
os.makedirs(os.environ['LOCALAPPDATA'], exist_ok=True)

# 延迟导入 gseapy
GP_AVAILABLE = False
gp = None
try:
    import gseapy as gp
    GP_AVAILABLE = True
except Exception:
    GP_AVAILABLE = False

# 绘图库
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
sns.set(style='whitegrid')

# 配置
INTERACTIONS_CSV = 'interactions.csv'
MUTATIONS_CSV = 'mutations.csv'
PANCANCER_DIR = 'pancancer_data'
OUTDIR = 'enrich_results'
GENE_LIST_DIR = os.path.join(OUTDIR, 'gene_lists_expanded')
KEGG_LIB = 'KEGG_2019_Human'
FDR_THRESHOLD = 0.05
TOP_TERMS = 20

# 基因别名小表
GENE_ALIAS_MAP = {
    'P53': 'TP53', 'P 53': 'TP53', 'TP-53': 'TP53'
}

# 停用词用于在交互文件中剔除常见英文噪声
STOPWORDS = set([
    'GENE','TUMOR','TUMOUR','EXPRESSION','FREQUENTLY','THEIR','THESE','THOSE','HAVE','NOT','ARE',
    'USING','WERE','BEEN','REGION','CONTACT','FUNCTION','MUTATIONS','PROTEIN','ACTIVATING',
    'INACTIVATING','INCREASE','INHERITED','ORIGINAL','OTHER','WHETHER','RECURRENT','SIX','THREE'
])


def clean_gene_symbol(s):
    if pd.isna(s):
        return None
    s = str(s).strip()
    # 常见非字母数字前后标点/括号移除
    s = re.sub(r"^[^A-Za-z0-9]+|[^A-Za-z0-9]+$", "", s)
    # 移除内部不常见字符
    s = re.sub(r"[^A-Za-z0-9\-_.]", "", s)
    if not s:
        return None
    # 别名映射
    if s in GENE_ALIAS_MAP:
        return GENE_ALIAS_MAP[s]
    # 大写标准化
    s_up = s.upper()
    return s_up


def is_valid_symbol(g):
    if not g:
        return False
    # 长度过滤（多数人类基因符号长度在2-8；允许短一点如 'EGF' 也允许）
    if len(g) < 2 or len(g) > 8:
        return False
    # 允许字母数字、连字符和下划线
    if not all(ch.isalnum() or ch in '-_' for ch in g):
        return False
    if g in STOPWORDS:
        return False
    if not any(ch.isalpha() for ch in g):
        return False
    return True


def sanitize_filename(s):
    return re.sub(r"[^0-9a-zA-Z-_\. ]", "_", s).replace(' ', '_')


def aggregate_genes(interactions_csv=INTERACTIONS_CSV, mutations_csv=MUTATIONS_CSV, pancancer_dir=PANCANCER_DIR):
    genes_by_cancer = defaultdict(set)

    # 1) interactions.csv
    if os.path.exists(interactions_csv):
        try:
            df = pd.read_csv(interactions_csv)
            # ensure lowercase columns access
            for _, row in df.iterrows():
                cancer = row.get('cancer_type') or row.get('cancer') or 'Unknown'
                cancer = str(cancer).strip()
                for col in ('source', 'target'):
                    if col in row and pd.notna(row[col]):
                        g = clean_gene_symbol(row[col])
                        if g and is_valid_symbol(g):
                            genes_by_cancer[cancer].add(g)
        except Exception:
            pass

    # 2) mutations.csv
    if os.path.exists(mutations_csv):
        try:
            dfm = pd.read_csv(mutations_csv)
            if 'gene' in dfm.columns:
                for _, row in dfm.iterrows():
                    cancer = row.get('cancer_type') or row.get('cancer') or 'Unknown'
                    cancer = str(cancer).strip()
                    val = row.get('gene')
                    if pd.notna(val):
                        g = clean_gene_symbol(val)
                        if g and is_valid_symbol(g):
                            genes_by_cancer[cancer].add(g)
        except Exception:
            pass

    # 3) pancancer_data files
    if os.path.isdir(pancancer_dir):
        for fname in sorted(os.listdir(pancancer_dir)):
            if not fname.lower().endswith(('.csv', '.tsv', '.txt')):
                continue
            fpath = os.path.join(pancancer_dir, fname)
            # guess cancer name from filename
            cancer_guess = os.path.splitext(fname)[0]
            cancer_guess = re.sub(r'_?tp53.*$', '', cancer_guess, flags=re.IGNORECASE)
            cancer_guess = cancer_guess.replace('_', ' ').strip()
            # try tab then comma
            d = None
            for sep in ['\t', ',']:
                try:
                    d = pd.read_csv(fpath, sep=sep, engine='python', low_memory=False)
                    if d.shape[1] > 1:
                        break
                except Exception:
                    d = None
            if d is None:
                try:
                    d = pd.read_csv(fpath, low_memory=False)
                except Exception:
                    continue
            candidate_cols = [c for c in d.columns if c.lower() in (
                'gene', 'genes', 'gene_symbol', 'gene name', 'symbol', 'source', 'target', 'gene_name')]
            found = False
            for col in candidate_cols:
                try:
                    for val in d[col].dropna().unique():
                        g = clean_gene_symbol(val)
                        if g and is_valid_symbol(g):
                            genes_by_cancer[cancer_guess].add(g)
                            found = True
                except Exception:
                    continue
            if not found:
                text_cols = [c for c in d.columns if d[c].dtype == object][:5]
                pattern = re.compile(r"\b[A-Z][A-Za-z0-9\-_]{1,7}\b")
                for col in text_cols:
                    try:
                        for val in d[col].dropna().astype(str).head(200):
                            for tok in set(pattern.findall(val)):
                                g = clean_gene_symbol(tok)
                                if g and is_valid_symbol(g):
                                    genes_by_cancer[cancer_guess].add(g)
                    except Exception:
                        continue

    # filter empties and sort
    genes_by_cancer = {c: sorted(list(gs)) for c, gs in genes_by_cancer.items() if len(gs) > 0}
    return genes_by_cancer


def save_gene_lists(genes_by_cancer, outdir=GENE_LIST_DIR):
    os.makedirs(outdir, exist_ok=True)
    for cancer, genes in genes_by_cancer.items():
        fname = os.path.join(outdir, f"{sanitize_filename(cancer)}.txt")
        with open(fname, 'w', encoding='utf-8') as fh:
            fh.write('\n'.join(genes))
    print(f"Saved {len(genes_by_cancer)} expanded gene lists to {outdir}")


# Enrichr wrapper with description-parameter fallback, only KEGG
def run_kegg_enrichment(genes_by_cancer, outdir=OUTDIR, lib=KEGG_LIB, fdr_threshold=FDR_THRESHOLD):
    os.makedirs(outdir, exist_ok=True)
    results = defaultdict(dict)

    if not GP_AVAILABLE:
        print('gseapy 未能导入，跳过在线富集步骤。只生成基因列表。')
        return results

    # 尝试获取可用库列表
    available_libs = set()
    try:
        lib_names = gp.get_library_name()
        if isinstance(lib_names, (list, tuple)):
            available_libs = set(lib_names)
    except Exception:
        available_libs = set()

    if available_libs and (lib not in available_libs and lib.lower() not in {x.lower() for x in available_libs}):
        print(f"Requested KEGG library '{lib}' not present in Enrichr available libraries; available sample: {list(available_libs)[:10]}")
        print('跳过在线富集，或检查网络/库名称。')
        return results

    for cancer, genes in genes_by_cancer.items():
        cname = sanitize_filename(cancer)
        cancer_dir = os.path.join(outdir, cname)
        os.makedirs(cancer_dir, exist_ok=True)
        print(f"\n=== Processing {cancer} ({len(genes)} genes) ===")

        if not genes:
            results[cancer][lib] = pd.DataFrame()
            continue

        # call enrichr with fallback for description argument
        try:
            enr = gp.enrichr(gene_list=genes,
                             description=f"{cname}_{lib}",
                             gene_sets=lib,
                             outdir=cancer_dir,
                             cutoff=fdr_threshold,
                             verbose=False)
        except TypeError as te:
            msg = str(te)
            if 'description' in msg or 'unexpected keyword' in msg:
                try:
                    enr = gp.enrichr(gene_list=genes,
                                     gene_sets=lib,
                                     outdir=cancer_dir,
                                     cutoff=fdr_threshold,
                                     verbose=False)
                except Exception as e2:
                    print(f"Enrichr failed for {cancer} {lib} on fallback call: {e2}")
                    results[cancer][lib] = pd.DataFrame()
                    continue
            else:
                print(f"Enrichr failed for {cancer} {lib}: {te}")
                results[cancer][lib] = pd.DataFrame()
                continue
        except Exception as e:
            print(f"Enrichr failed for {cancer} {lib}: {e}")
            results[cancer][lib] = pd.DataFrame()
            continue

        df = enr.results if hasattr(enr, 'results') and enr.results is not None else pd.DataFrame()
        csv_path = os.path.join(cancer_dir, f"{lib}_enrichr_all.csv")
        try:
            df.to_csv(csv_path, index=False, encoding='utf-8')
        except Exception:
            pass
        results[cancer][lib] = df

        # plotting top terms
        try:
            top_df = df.head(TOP_TERMS)
            if not top_df.empty:
                bar_out = os.path.join(cancer_dir, f"{lib}_top{TOP_TERMS}.png")
                gp.plot.barplot(top_df, title=f"{cancer} - {lib}", ofname=bar_out)
        except Exception as e:
            print(f"Plotting failed for {cancer} {lib}: {e}")

    return results


def build_pathway_matrix(all_results, lib_key=KEGG_LIB, outcsv=os.path.join(OUTDIR, 'pathway_matrix_kegg.csv'), min_fdr=FDR_THRESHOLD):
    pathways = set()
    cancers = sorted(all_results.keys())
    for cancer in cancers:
        df = all_results[cancer].get(lib_key)
        if df is None or df.empty:
            continue
        if 'Term' in df.columns:
            pathways.update(df['Term'].tolist())
    pathways = sorted(pathways)
    if not pathways:
        print('No pathways found in results; skipping matrix build.')
        return pd.DataFrame()

    mat = pd.DataFrame(0.0, index=pathways, columns=cancers)
    for cancer in cancers:
        df = all_results[cancer].get(lib_key)
        if df is None or df.empty:
            continue
        for _, row in df.iterrows():
            term = row.get('Term')
            # try adjusted p-value columns
            adj = None
            for colname in ['Adjusted P-value', 'Adjusted P value', 'Adjusted PValue', 'P-value', 'P.value', 'P value']:
                if colname in row.index:
                    adj = row[colname]
                    break
            if adj is None:
                adj = row.get('P-value', 1.0)
            try:
                adj = float(adj)
            except Exception:
                adj = 1.0
            if adj <= min_fdr and adj > 0:
                mat.at[term, cancer] = -math.log10(max(adj, 1e-300))

    try:
        mat.to_csv(outcsv, encoding='utf-8')
        print(f"Saved pathway matrix to {outcsv}")
    except Exception:
        pass
    return mat


def plot_heatmap(mat, outpng=os.path.join(OUTDIR, 'pathway_heatmap_across_cancers.png'), min_cancers=2):
    if mat is None or mat.empty:
        print('No matrix to plot; skipping heatmap')
        return None
    mask = (mat > 0).sum(axis=1) >= min_cancers
    sel = mat[mask]
    if sel.empty:
        print('No pathways passed the min_cancers threshold; skipping heatmap')
        return None
    data = sel.replace(0, np.nan).fillna(0)
    sns.clustermap(data, cmap='Reds', figsize=(10, max(6, 0.2 * data.shape[0])))
    plt.savefig(outpng, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved heatmap to {outpng}")
    return outpng


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('--no-enrich', action='store_true', help='Only generate expanded gene lists, do not run enrichment')
    args = parser.parse_args(argv)

    # remove and recreate output dirs if they don't exist (user said they deleted enrich_results)
    if os.path.exists(OUTDIR):
        # leave content, but ensure GENE_LIST_DIR exists
        pass
    os.makedirs(GENE_LIST_DIR, exist_ok=True)

    genes_by_cancer = aggregate_genes()
    if not genes_by_cancer:
        print('No genes found in inputs. Ensure interactions.csv or pancancer_data contain gene names.')
        return

    save_gene_lists(genes_by_cancer, outdir=GENE_LIST_DIR)

    if args.no_enrich:
        print('Finished (no enrichment requested).')
        return

    # run KEGG enrichment
    all_results = run_kegg_enrichment(genes_by_cancer)
    if not all_results:
        print('No enrichment results (gseapy may be unavailable or KEGG library missing).')
        return

    kegg_mat = build_pathway_matrix(all_results, lib_key=KEGG_LIB, outcsv=os.path.join(OUTDIR, 'pathway_matrix_kegg.csv'))
    plot_heatmap(kegg_mat, outpng=os.path.join(OUTDIR, 'pathway_heatmap_across_cancers.png'))
    print('\nAll done. Results in', OUTDIR)


if __name__ == '__main__':
    main()
