#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
注意：富集分析需要什么数据源？是否是 demo_tp53_analysis.py 生成的 interactions.csv 和 mutations.csv
富集结果如何分析
输出：=== Processing Head and Neck Squamous Cell Carcinoma (37 genes) ===
2025-11-11 22:46:10,552 [WARNING] Input library not found: GO_Biological_Process_2018. Skip
Enrichr failed for Head and Neck Squamous Cell Carcinoma GO_Biological_Process_2018 on fallback call: No GeneSets are valid !!! Check your gene_sets input.


GO 与 KEGG 富集批量分析脚本

功能：
- 从 interactions.csv 和 mutations.csv 中按 cancer_type 聚合基因列表
- 对每个癌症执行 Enrichr 富集（GO_Biological_Process_2018, KEGG_2019_Human）
- 保存每个癌症的富集结果 CSV，并保存 top 富集图（barplot）
- 汇总所有癌症的 KEGG 富集为 pathway x cancer 矩阵并输出热图

依赖：gseapy, pandas, numpy, seaborn, matplotlib

用法：
    python go_kegg_enrichment.py

"""
import os
import re
import sys
import math
from collections import defaultdict

import pandas as pd
import numpy as np

# 尽量在脚本内延迟导入可能导致 GUI 阻塞的绘图库

# 富集工具
# 在导入可能会创建系统级缓存的库之前，先设置本地缓存目录（避免写入 C:\Users）
DEFAULT_LOCALAPPDATA = os.path.abspath(os.path.join(os.getcwd(), '.local_appdata'))
os.environ.setdefault('LOCALAPPDATA', DEFAULT_LOCALAPPDATA)
os.makedirs(os.environ['LOCALAPPDATA'], exist_ok=True)

GP_AVAILABLE = False
try:
    import gseapy as gp
    GP_AVAILABLE = True
except Exception:
    GP_AVAILABLE = False

# 绘图
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
sns.set(style='whitegrid')

# ---- 配置 ----
INTERACTIONS_CSV = 'interactions.csv'
MUTATIONS_CSV = 'mutations.csv'
OUTDIR = 'enrich_results'
GENE_LIST_DIR = os.path.join(OUTDIR, 'gene_lists')
LIBS = ['GO_Biological_Process_2018', 'KEGG_2019_Human']
FDR_THRESHOLD = 0.05
TOP_TERMS = 20

# 小的基因名标准化映射
GENE_ALIAS_MAP = {
    'P53': 'TP53',
    'P 53': 'TP53',
    'TP-53': 'TP53',
}

# 基因名清洗函数
def clean_gene_symbol(s):
    if pd.isna(s):
        return None
    s = str(s).strip()
    # 移除不必要的标点
    s = re.sub(r"[^A-Za-z0-9\-_.]", "", s)
    if not s:
        return None
    # 映射别名
    if s in GENE_ALIAS_MAP:
        return GENE_ALIAS_MAP[s]
    # 若以数字开头或全大写/混合，返回上层
    return s.upper()


def aggregate_genes(interactions_csv=INTERACTIONS_CSV, mutations_csv=MUTATIONS_CSV, pancancer_dir='pancancer_data'):
    """从交互、突变表以及 pancancer_data 目录下的所有 CSV 文件中按 cancer_type 聚合基因列表

    规则：
    - 优先使用显式的基因列 (gene, source, target, symbol, gene_name)
    - 若没有显式列，则尝试从文本列中用正则抽取基因样式的 token
    - 癌症类型优先取文件名中的癌症信息（如果可用），否则使用文件内的 'cancer_type' 列
    """
    genes_by_cancer = defaultdict(set)

    # 1) 来自 interactions.csv 的信息
    if os.path.exists(interactions_csv):
        try:
            df = pd.read_csv(interactions_csv)
            for col in ['source', 'target']:
                if col in df.columns:
                    for _, row in df[[col, 'cancer_type']].dropna(subset=[col]).iterrows():
                        gene_raw = row[col]
                        cancer = row['cancer_type'] if 'cancer_type' in row else 'Unknown'
                        g = clean_gene_symbol(gene_raw)
                        if g and len(g) <= 20 and re.search(r'[A-Z]', g):
                            genes_by_cancer[cancer].add(g)
        except Exception:
            pass

    # 2) 来自 mutations.csv 的信息
    if os.path.exists(mutations_csv):
        try:
            dfm = pd.read_csv(mutations_csv)
            if 'gene' in dfm.columns:
                for _, row in dfm[['gene', 'cancer_type']].dropna(subset=['gene']).iterrows():
                    gene_raw = row['gene']
                    cancer = row['cancer_type'] if 'cancer_type' in row else 'Unknown'
                    g = clean_gene_symbol(gene_raw)
                    if g and len(g) <= 20 and re.search(r'[A-Z]', g):
                        genes_by_cancer[cancer].add(g)
        except Exception:
            pass

    # 3) 扫描 pancancer_data 目录下的 CSV 文件（优先）
    if os.path.isdir(pancancer_dir):
        for fname in sorted(os.listdir(pancancer_dir)):
            if not fname.lower().endswith('.csv'):
                continue
            fpath = os.path.join(pancancer_dir, fname)
            # 通过文件名猜测癌症类型（去掉后缀中可能的 _TP53_data 等）
            cancer_guess = os.path.splitext(fname)[0]
            # 清理常见后缀
            cancer_guess = re.sub(r'_?tp53.*$', '', cancer_guess, flags=re.IGNORECASE)
            cancer_guess = cancer_guess.replace('_', ' ').strip()
            # 先尝试常见分隔符（\t 或 ,），以兼容不同格式的 pancancer 文件
            d = None
            for sep in ['\t', ',']:
                try:
                    d = pd.read_csv(fpath, sep=sep, engine='python', low_memory=False)
                    if d.shape[1] > 1:
                        break
                except Exception:
                    d = None
            if d is None:
                # 尝试不指定分隔符的默认读取
                try:
                    d = pd.read_csv(fpath, low_memory=False)
                except Exception:
                    continue

            # 候选基因列
            candidate_cols = [c for c in d.columns if c.lower() in (
                'gene', 'genes', 'gene_symbol', 'gene name', 'symbol', 'source', 'target', 'gene_name')]

            found = False
            for col in candidate_cols:
                try:
                    for val in d[col].dropna().unique():
                        g = clean_gene_symbol(val)
                        if g and len(g) <= 20 and re.search(r'[A-Z]', g):
                            genes_by_cancer[cancer_guess].add(g)
                            found = True
                except Exception:
                    continue

            # 如果没有显式列，从文本列中抽取可能的基因名（保守策略）
            if not found:
                # 仅扫描前几列以节省时间
                text_cols = [c for c in d.columns if d[c].dtype == object][:5]
                pattern = re.compile(r"\b[A-Z][A-Za-z0-9\-]{1,10}\b")
                for col in text_cols:
                    try:
                        for val in d[col].dropna().astype(str).head(200):
                            for tok in set(pattern.findall(val)):
                                g = clean_gene_symbol(tok)
                                if g and len(g) <= 20 and re.search(r'[A-Z]', g):
                                    genes_by_cancer[cancer_guess].add(g)
                    except Exception:
                        continue

    # 过滤空集并排序
    genes_by_cancer = {c: sorted(list(gs)) for c, gs in genes_by_cancer.items() if len(gs) > 0}
    return genes_by_cancer


def save_gene_lists(genes_by_cancer, outdir=GENE_LIST_DIR):
    os.makedirs(outdir, exist_ok=True)
    for cancer, genes in genes_by_cancer.items():
        fname = os.path.join(outdir, f"{sanitize_filename(cancer)}.txt")
        with open(fname, 'w', encoding='utf-8') as fh:
            fh.write('\n'.join(genes))
    print(f"Saved {len(genes_by_cancer)} gene lists to {outdir}")


def sanitize_filename(s):
    return re.sub(r"[^0-9a-zA-Z-_\. ]", "_", s).replace(' ', '_')


def run_enrichment(genes_by_cancer, outdir=OUTDIR, libs=LIBS, fdr_threshold=FDR_THRESHOLD):
    os.makedirs(outdir, exist_ok=True)
    results = defaultdict(dict)

    if not GP_AVAILABLE:
        print("gseapy 未能导入，跳过在线富集步骤。请确认网络/包安装，或使用 --no-enrich 仅生成基因列表。")

    # 如果 gseapy 可用，查询当前可用的 Enrichr 库并过滤请求的 libs
    available_libs = set()
    if GP_AVAILABLE:
        try:
            # gp.get_library_name() 可列出 Enrichr 的可用库（取决于 gseapy 版本与网络）
            lib_names = gp.get_library_name()
            if isinstance(lib_names, (list, tuple)):
                available_libs = set(lib_names)
        except Exception:
            # 无法列出可用库（可能因网络或 gseapy 版本差异），保留 available_libs 为空集
            available_libs = set()

    # 计算实际将使用的库，并向用户报告缺失的库
    libs_to_use = []
    if GP_AVAILABLE and available_libs:
        lower_av = {x.lower() for x in available_libs}
        for lib in libs:
            if lib in available_libs or lib.lower() in lower_av:
                libs_to_use.append(lib)
            else:
                print(f"Warning: requested library '{lib}' not found in Enrichr available libraries; it will be skipped.")
    else:
        # 如果无法获取可用库列表，保守做法：尝试原始请求的 libs（gseapy 将在运行时报告缺失）
        libs_to_use = list(libs)

    for cancer, genes in genes_by_cancer.items():
        cname = sanitize_filename(cancer)
        cancer_dir = os.path.join(outdir, cname)
        os.makedirs(cancer_dir, exist_ok=True)
        print(f"\n=== Processing {cancer} ({len(genes)} genes) ===")

        for lib in libs_to_use:
            if not GP_AVAILABLE:
                print(f"  跳过 {lib} 富集（gseapy 不可用）")
                results[cancer][lib] = pd.DataFrame()
                continue

            try:
                # 首先尝试带 description 参数的调用（某些 gseapy 版本支持）
                enr = gp.enrichr(gene_list=genes,
                                 description=f"{cname}_{lib}",
                                 gene_sets=lib,
                                 outdir=cancer_dir,
                                 cutoff=fdr_threshold,
                                 verbose=False)
            except TypeError as te:
                # 某些 gseapy 版本不接受 description 参数，尝试不带 description 的回退调用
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
                # 打印简短提示并继续
                results[cancer][lib] = pd.DataFrame()
                continue

            df = enr.results if hasattr(enr, 'results') and enr.results is not None else pd.DataFrame()
            # 保存完整表
            csv_path = os.path.join(cancer_dir, f"{lib}_enrichr_all.csv")
            df.to_csv(csv_path, index=False, encoding='utf-8')
            results[cancer][lib] = df

            # 画 top 条形图
            try:
                top_df = df.head(TOP_TERMS)
                if not top_df.empty:
                    # gseapy 的 barplot 需要指定 ofname
                    bar_out = os.path.join(cancer_dir, f"{lib}_top{TOP_TERMS}.png")
                    gp.plot.barplot(top_df, title=f"{cancer} - {lib}", ofname=bar_out)
            except Exception as e:
                print(f"Plotting failed for {cancer} {lib}: {e}")

    return results


def build_pathway_matrix(all_results, lib_key='KEGG_2019_Human', outcsv='pathway_matrix_kegg.csv', min_fdr=FDR_THRESHOLD):
    # 收集所有 pathway
    pathways = set()
    cancers = sorted(all_results.keys())
    for cancer in cancers:
        df = all_results[cancer].get(lib_key)
        if df is None or df.empty:
            continue
        pathways.update(df['Term'].tolist())
    pathways = sorted(pathways)
    mat = pd.DataFrame(0.0, index=pathways, columns=cancers)

    for cancer in cancers:
        df = all_results[cancer].get(lib_key)
        if df is None or df.empty:
            continue
        # 识别列名
        for _, row in df.iterrows():
            term = row.get('Term')
            # Enrichr 表头可能为 'Adjusted P-value' 或 'P-value'
            adj = None
            for colname in ['Adjusted P-value', 'Adjusted P value', 'Adjusted PValue', 'P-value', 'P.value', 'P value']:
                if colname in row.index:
                    adj = row[colname]
                    break
            # 如果没有找到列，尝试 'P-value'
            if adj is None:
                adj = row.get('P-value', 1.0)
            try:
                adj = float(adj)
            except Exception:
                adj = 1.0
            if adj <= min_fdr and adj > 0:
                mat.at[term, cancer] = -math.log10(max(adj, 1e-300))

    mat.to_csv(outcsv, encoding='utf-8')
    print(f"Saved pathway matrix to {outcsv}")
    return mat


def plot_heatmap(mat, outpng='pathway_heatmap_across_cancers.png', min_cancers=2):
    # 筛选在至少 min_cancers 显著的路径
    mask = (mat > 0).sum(axis=1) >= min_cancers
    sel = mat[mask]
    if sel.empty:
        print("No pathways passed the min_cancers threshold; skipping heatmap")
        return None
    # 为可视化替换 0 为 NaN 再填充 0
    data = sel.replace(0, np.nan).fillna(0)
    sns.clustermap(data, cmap='Reds', figsize=(10, max(6, 0.2 * data.shape[0])))
    plt.savefig(outpng, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved heatmap to {outpng}")
    return outpng


def main():
    genes_by_cancer = aggregate_genes()
    if not genes_by_cancer:
        print("No genes found in inputs. Ensure demo_interactions.csv or demo_mutations.csv exist and contain gene names.")
        return
    save_gene_lists(genes_by_cancer)
    all_results = run_enrichment(genes_by_cancer)
    # 构建 KEGG 矩阵并绘图
    kegg_mat = build_pathway_matrix(all_results, lib_key='KEGG_2019_Human', outcsv=os.path.join(OUTDIR, 'pathway_matrix_kegg.csv'))
    plot_heatmap(kegg_mat, outpng=os.path.join(OUTDIR, 'pathway_heatmap_across_cancers.png'))
    print('\nAll done. Results in', OUTDIR)


if __name__ == '__main__':
    main()
