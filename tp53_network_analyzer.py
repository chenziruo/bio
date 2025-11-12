#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TP53调控网络分析系统
用于从文献数据中提取TP53相关的分子相互作用网络并进行可视化分析
核心分析系统
1. 加载数据
2. 提取分子相互作用和突变信息
3. 构建网络
4. 计算网络指标
5. 可视化网络
6. 生成报告
"""

import pandas as pd
import numpy as np
import re
import os
import networkx as nx
import matplotlib.pyplot as plt
import seaborn as sns
from collections import defaultdict, Counter
import warnings

warnings.filterwarnings("ignore")

# 设置中文字体
plt.rcParams["font.sans-serif"] = ["SimHei", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


class TP53NetworkAnalyzer:
    """TP53调控网络分析器"""

    def __init__(self, data_dir="pancancer_data"):
        self.data_dir = data_dir
        self.gene_patterns = self._compile_gene_patterns()
        self.interaction_patterns = self._compile_interaction_patterns()
        self.mutation_patterns = self._compile_mutation_patterns()

        # 存储分析结果
        self.all_data = None
        self.interactions = []
        self.mutations = []
        self.networks = {}
        self.network_stats = {}

    def _compile_gene_patterns(self):
        """编译基因识别模式"""
        # 常见基因命名模式
        gene_pattern = r"\b([A-Z][A-Z0-9]{2,}[A-Z0-9]*)\b"

        # 特定基因列表（可扩展）
        known_genes = [
            "TP53",
            "p53",
            "MDM2",
            "MDM4",
            "CDKN1A",
            "p21",
            "BAX",
            "BCL2",
            "PUMA",
            "NOXA",
            "ATM",
            "ATR",
            "CHEK1",
            "CHEK2",
            "DNA-PK",
            "BRCA1",
            "BRCA2",
            "p73",
            "p63",
            "MYC",
            "RB1",
            "E2F1",
            "CCND1",
            "CDK2",
            "CDK4",
            "CDK6",
            "EGFR",
            "PI3K",
            "AKT",
            "mTOR",
            "NF-kappaB",
            "NFKB1",
            "STAT3",
            "JUN",
            "FOS",
            "VEGF",
            "HIF1A",
            "PTEN",
            "PIK3CA",
            "KRAS",
            "BRAF",
            "TGF-beta",
            "TGFBR1",
            "TGFBR2",
            "SMAD2",
            "SMAD3",
            "SMAD4",
            "WNT",
            "CTNNB1",
            "APC",
            "GSK3B",
            "AXIN1",
        ]

        return {
            "general": re.compile(gene_pattern),
            "known_genes": known_genes,
            "gene_aliases": {
                "p53": "TP53",
                "p21": "CDKN1A",
                "p73": "TP73",
                "p63": "TP63",
                "NF-kappaB": "NFKB1",
                "TGF-beta": "TGFB1",
                "beta-catenin": "CTNNB1",
            },
        }

    def _compile_interaction_patterns(self):
        """编译分子相互作用模式"""
        patterns = {
            "activation": [
                r"(\w+)\s+activ\w*\s+(\w+)",
                r"(\w+)\s+induc\w*\s+(\w+)",
                r"(\w+)\s+upregulat\w*\s+(\w+)",
                r"(\w+)\s+stimulat\w*\s+(\w+)",
                r"(\w+)\s+promot\w*\s+(\w+)",
                r"(\w+)\s+enhanc\w*\s+(\w+)",
                r"(\w+)\s+trigger\w*\s+(\w+)",
            ],
            "inhibition": [
                r"(\w+)\s+inhibit\w*\s+(\w+)",
                r"(\w+)\s+suppress\w*\s+(\w+)",
                r"(\w+)\s+repress\w*\s+(\w+)",
                r"(\w+)\s+downregulat\w*\s+(\w+)",
                r"(\w+)\s+reduc\w*\s+(\w+)",
                r"(\w+)\s+block\w*\s+(\w+)",
                r"(\w+)\s+prevent\w*\s+(\w+)",
            ],
            "binding": [
                r"(\w+)\s+bind\w*\s+(to\s+)?(\w+)",
                r"(\w+)\s+interact\w*\s+(with\s+)?(\w+)",
                r"(\w+)\s+associat\w*\s+(with\s+)?(\w+)",
                r"(\w+)\s+complex\w*\s+(with\s+)?(\w+)",
            ],
            "phosphorylation": [
                r"(\w+)\s+phosphorylat\w*\s+(\w+)",
                r"(\w+)\s+dephosphorylat\w*\s+(\w+)",
            ],
            "regulation": [
                r"(\w+)\s+regulat\w*\s+(\w+)",
                r"(\w+)\s+control\w*\s+(\w+)",
                r"(\w+)\s+modulat\w*\s+(\w+)",
                r"(\w+)\s+affect\w*\s+(\w+)",
            ],
        }

        # 编译正则表达式
        compiled_patterns = {}
        for interaction_type, pattern_list in patterns.items():
            compiled_patterns[interaction_type] = [
                re.compile(p, re.IGNORECASE) for p in pattern_list
            ]

        return compiled_patterns

    def _compile_mutation_patterns(self):
        """编译突变信息模式"""
        patterns = {
            "mutation_general": re.compile(r"(\w+)\s+mutat\w*", re.IGNORECASE),
            "specific_mutation": re.compile(r"([A-Z]\d+[A-Z])", re.IGNORECASE),
            "mutation_type": re.compile(
                r"(missense|nonsense|frameshift|deletion|insertion|splice)\s+mutat\w*",
                re.IGNORECASE,
            ),
            "mutation_status": re.compile(
                r"(wild[_\s]*type|mutant|wt|mt)\s+(\w+)", re.IGNORECASE
            ),
            "hotspot_mutation": re.compile(
                r"(R175H|G245S|R248Q|R248W|R249S|R273C|R273H|R282W)", re.IGNORECASE
            ),
        }
        return patterns

    def load_all_data(self):
        """加载所有癌症类型的数据"""
        all_files = []
        cancer_types = []

        if not os.path.exists(self.data_dir):
            raise FileNotFoundError(f"数据目录 {self.data_dir} 不存在")

        for filename in os.listdir(self.data_dir):
            if (
                filename.endswith("_TP53_data.csv")
                and filename != "all_TP53_data_raw.tsv"
            ):
                filepath = os.path.join(self.data_dir, filename)
                try:
                    df = pd.read_csv(filepath, sep="\t", encoding="utf-8")
                    if len(df) > 0:
                        all_files.append(df)
                        cancer_type = filename.replace("_TP53_data.csv", "").replace(
                            "_", " "
                        )
                        cancer_types.append(cancer_type)
                        print(f"加载 {cancer_type}: {len(df)} 条记录")
                except Exception as e:
                    print(f"加载文件 {filename} 时出错: {e}")

        if all_files:
            self.all_data = pd.concat(all_files, ignore_index=True)
            print(
                f"总计加载 {len(self.all_data)} 条记录，覆盖 {len(cancer_types)} 种癌症类型"
            )
        else:
            raise ValueError("未找到有效的数据文件")

        return self.all_data

    def extract_gene_mentions(self, text):
        """从文本中提取基因提及"""
        genes = set()

        # 首先查找已知基因
        for gene in self.gene_patterns["known_genes"]:
            if re.search(r"\b" + re.escape(gene) + r"\b", text, re.IGNORECASE):
                genes.add(gene.upper())

        # 查找一般基因模式
        matches = self.gene_patterns["general"].findall(text)
        for match in matches:
            if len(match) >= 3 and match.isupper():  # 过滤条件
                genes.add(match)

        # 处理基因别名
        for alias, canonical in self.gene_patterns["gene_aliases"].items():
            if re.search(r"\b" + re.escape(alias) + r"\b", text, re.IGNORECASE):
                genes.add(canonical)

        return list(genes)

    def extract_interactions(self, text, cancer_type):
        """从文本中提取分子相互作用"""
        interactions = []
        genes_in_text = self.extract_gene_mentions(text)

        if "TP53" not in genes_in_text and "p53" not in genes_in_text:
            return interactions

        for interaction_type, patterns in self.interaction_patterns.items():
            for pattern in patterns:
                matches = pattern.findall(text)
                for match in matches:
                    if isinstance(match, tuple):
                        if len(match) >= 2:
                            gene1 = match[0].strip()
                            gene2 = match[-1].strip()  # 取最后一个非空元素
                        else:
                            continue
                    else:
                        continue

                    # 标准化基因名
                    gene1 = self._standardize_gene_name(gene1)
                    gene2 = self._standardize_gene_name(gene2)

                    if gene1 and gene2 and gene1 != gene2:
                        if gene1 in genes_in_text or gene2 in genes_in_text:
                            interactions.append(
                                {
                                    "source": gene1,
                                    "target": gene2,
                                    "interaction_type": interaction_type,
                                    "cancer_type": cancer_type,
                                    "evidence_text": (
                                        text[:200] + "..." if len(text) > 200 else text
                                    ),
                                }
                            )

        return interactions

    def extract_mutations(self, text, cancer_type):
        """从文本中提取突变信息"""
        mutations = []

        # 提取一般突变信息
        general_matches = self.mutation_patterns["mutation_general"].findall(text)
        for gene in general_matches:
            gene = self._standardize_gene_name(gene)
            if gene:
                mutations.append(
                    {
                        "gene": gene,
                        "mutation_type": "general",
                        "mutation_detail": "",
                        "cancer_type": cancer_type,
                        "evidence_text": (
                            text[:200] + "..." if len(text) > 200 else text
                        ),
                    }
                )

        # 提取特定突变
        specific_matches = self.mutation_patterns["specific_mutation"].findall(text)
        for mutation in specific_matches:
            mutations.append(
                {
                    "gene": "TP53",  # 假设特定突变都是TP53的
                    "mutation_type": "specific",
                    "mutation_detail": mutation,
                    "cancer_type": cancer_type,
                    "evidence_text": text[:200] + "..." if len(text) > 200 else text,
                }
            )

        # 提取热点突变
        hotspot_matches = self.mutation_patterns["hotspot_mutation"].findall(text)
        for mutation in hotspot_matches:
            mutations.append(
                {
                    "gene": "TP53",
                    "mutation_type": "hotspot",
                    "mutation_detail": mutation,
                    "cancer_type": cancer_type,
                    "evidence_text": text[:200] + "..." if len(text) > 200 else text,
                }
            )

        return mutations

    def _standardize_gene_name(self, gene_name):
        """标准化基因名称"""
        if not gene_name or len(gene_name) < 2:
            return None

        gene_name = gene_name.strip().upper()

        # 处理已知别名
        if gene_name.lower() in self.gene_patterns["gene_aliases"]:
            return self.gene_patterns["gene_aliases"][gene_name.lower()]

        # 过滤常见的非基因词汇
        excluded_words = {
            "THE",
            "AND",
            "OR",
            "WITH",
            "BY",
            "TO",
            "OF",
            "IN",
            "FOR",
            "AS",
            "AT",
            "CELLS",
            "CELL",
            "TUMOR",
            "CANCER",
            "GENE",
            "PROTEIN",
            "EXPRESSION",
            "MUTATION",
            "WILD",
            "TYPE",
            "MUTANT",
            "STUDY",
            "ANALYSIS",
            "RESULT",
        }

        if gene_name in excluded_words or len(gene_name) < 3:
            return None

        return gene_name

    def analyze_all_data(self):
        """分析所有数据提取相互作用和突变信息"""
        if self.all_data is None:
            self.load_all_data()

        print("开始提取分子相互作用和突变信息...")

        all_interactions = []
        all_mutations = []

        for idx, row in self.all_data.iterrows():
            if idx % 500 == 0:
                print(f"处理进度: {idx}/{len(self.all_data)}")

            text = row["Sentence"]
            cancer_type = row["Cancer"]

            # 提取相互作用
            interactions = self.extract_interactions(text, cancer_type)
            all_interactions.extend(interactions)

            # 提取突变
            mutations = self.extract_mutations(text, cancer_type)
            all_mutations.extend(mutations)

        self.interactions = pd.DataFrame(all_interactions)
        self.mutations = pd.DataFrame(all_mutations)

        print(f"提取完成:")
        print(f"  相互作用: {len(self.interactions)} 条")
        print(f"  突变信息: {len(self.mutations)} 条")

        return self.interactions, self.mutations

    def build_networks(self, min_evidence=2):
        """构建分子相互作用网络"""
        if len(self.interactions) == 0:
            print("请先运行 analyze_all_data() 提取相互作用")
            return

        print(f"构建网络，最小证据阈值: {min_evidence}")

        # 整体网络
        self.networks["global"] = self._build_single_network(
            self.interactions, min_evidence
        )

        # 按癌症类型构建网络
        cancer_types = self.interactions["cancer_type"].unique()
        for cancer_type in cancer_types:
            cancer_interactions = self.interactions[
                self.interactions["cancer_type"] == cancer_type
            ]
            if len(cancer_interactions) >= min_evidence:
                self.networks[cancer_type] = self._build_single_network(
                    cancer_interactions, min_evidence
                )

        print(f"构建了 {len(self.networks)} 个网络")
        return self.networks

    def _build_single_network(self, interactions_df, min_evidence):
        """构建单个网络"""
        G = nx.DiGraph()

        # 统计边的证据数量
        edge_counts = (
            interactions_df.groupby(["source", "target", "interaction_type"])
            .size()
            .reset_index(name="evidence_count")
        )

        # 添加边
        for _, row in edge_counts.iterrows():
            if row["evidence_count"] >= min_evidence:
                G.add_edge(
                    row["source"],
                    row["target"],
                    interaction_type=row["interaction_type"],
                    evidence_count=row["evidence_count"],
                    weight=row["evidence_count"],
                )

        # 添加节点属性
        for node in G.nodes():
            # 计算节点的中心性
            G.nodes[node]["degree"] = G.degree(node)
            G.nodes[node]["in_degree"] = G.in_degree(node)
            G.nodes[node]["out_degree"] = G.out_degree(node)

        return G

    def calculate_network_metrics(self):
        """计算网络指标"""
        metrics = {}

        for network_name, G in self.networks.items():
            if len(G.nodes()) == 0:
                continue

            metrics[network_name] = {
                "nodes": len(G.nodes()),
                "edges": len(G.edges()),
                "density": nx.density(G),
                "avg_clustering": nx.average_clustering(G.to_undirected()),
                "avg_path_length": self._safe_avg_path_length(G),
                "centrality_betweenness": nx.betweenness_centrality(G),
                "centrality_closeness": nx.closeness_centrality(G),
                "centrality_degree": nx.degree_centrality(G),
            }

            # 找出关键节点（以TP53为中心）
            if "TP53" in G.nodes():
                tp53_neighbors = list(G.neighbors("TP53"))
                tp53_predecessors = list(G.predecessors("TP53"))
                metrics[network_name]["tp53_targets"] = tp53_neighbors
                metrics[network_name]["tp53_regulators"] = tp53_predecessors

        self.network_stats = metrics
        return metrics

    def _safe_avg_path_length(self, G):
        """安全计算平均路径长度"""
        try:
            if nx.is_connected(G.to_undirected()):
                return nx.average_shortest_path_length(G)
            else:
                # 对于非连通图，计算最大连通分量的平均路径长度
                largest_cc = max(nx.connected_components(G.to_undirected()), key=len)
                subG = G.subgraph(largest_cc)
                return nx.average_shortest_path_length(subG)
        except:
            return float("inf")

    def visualize_network(
        self, network_name="global", save_path=None, figsize=(15, 12)
    ):
        """可视化网络"""
        if network_name not in self.networks:
            print(f"网络 {network_name} 不存在")
            return

        G = self.networks[network_name]
        if len(G.nodes()) == 0:
            print(f"网络 {network_name} 为空")
            return

        plt.figure(figsize=figsize)

        # 使用spring layout
        pos = nx.spring_layout(G, k=3, iterations=50)

        # 绘制边
        edge_colors = []
        edge_widths = []
        for u, v, d in G.edges(data=True):
            interaction_type = d.get("interaction_type", "regulation")
            evidence_count = d.get("evidence_count", 1)

            # 边颜色根据相互作用类型
            color_map = {
                "activation": "green",
                "inhibition": "red",
                "binding": "blue",
                "phosphorylation": "orange",
                "regulation": "gray",
            }
            edge_colors.append(color_map.get(interaction_type, "gray"))
            edge_widths.append(min(evidence_count * 0.5, 5))  # 限制最大宽度

        nx.draw_networkx_edges(
            G,
            pos,
            edge_color=edge_colors,
            width=edge_widths,
            alpha=0.7,
            arrows=True,
            arrowsize=20,
        )

        # 绘制节点
        node_sizes = []
        node_colors = []
        for node in G.nodes():
            degree = G.degree(node)
            node_sizes.append(min(degree * 100 + 300, 2000))  # 基于度数调整大小

            if node == "TP53":
                node_colors.append("red")
            elif degree > 5:
                node_colors.append("orange")
            else:
                node_colors.append("lightblue")

        nx.draw_networkx_nodes(
            G, pos, node_color=node_colors, node_size=node_sizes, alpha=0.8
        )

        # 绘制标签
        nx.draw_networkx_labels(G, pos, font_size=8, font_weight="bold")

        plt.title(f"TP53调控网络 - {network_name}", fontsize=16, fontweight="bold")
        plt.axis("off")

        # 添加图例
        legend_elements = [
            plt.Line2D([0], [0], color="green", lw=2, label="激活"),
            plt.Line2D([0], [0], color="red", lw=2, label="抑制"),
            plt.Line2D([0], [0], color="blue", lw=2, label="结合"),
            plt.Line2D([0], [0], color="orange", lw=2, label="磷酸化"),
            plt.Line2D([0], [0], color="gray", lw=2, label="调控"),
        ]
        plt.legend(handles=legend_elements, loc="upper right")

        plt.tight_layout()

        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches="tight")
            print(f"网络图已保存到: {save_path}")

        plt.show()

    def generate_network_report(self, save_path="network_analysis_report.txt"):
        """生成网络分析报告"""
        with open(save_path, "w", encoding="utf-8") as f:
            f.write("TP53调控网络分析报告\n")
            f.write("=" * 50 + "\n\n")

            # 整体统计
            f.write("1. 数据概览\n")
            f.write("-" * 30 + "\n")
            f.write(
                f"总文献记录数: {len(self.all_data) if self.all_data is not None else 0}\n"
            )
            f.write(f"提取的相互作用数: {len(self.interactions)}\n")
            f.write(f"提取的突变信息数: {len(self.mutations)}\n")
            f.write(f"构建的网络数: {len(self.networks)}\n\n")

            # 网络统计
            f.write("2. 网络统计信息\n")
            f.write("-" * 30 + "\n")
            for network_name, stats in self.network_stats.items():
                f.write(f"\n{network_name}:\n")
                f.write(f"  节点数: {stats['nodes']}\n")
                f.write(f"  边数: {stats['edges']}\n")
                f.write(f"  网络密度: {stats['density']:.4f}\n")
                f.write(f"  平均聚类系数: {stats['avg_clustering']:.4f}\n")
                f.write(f"  平均路径长度: {stats['avg_path_length']:.4f}\n")

                if "tp53_targets" in stats:
                    f.write(f"  TP53调控的基因数: {len(stats['tp53_targets'])}\n")
                    f.write(f"  调控TP53的基因数: {len(stats['tp53_regulators'])}\n")

            # 突变统计
            f.write("\n3. 突变信息统计\n")
            f.write("-" * 30 + "\n")
            if len(self.mutations) > 0:
                mutation_stats = self.mutations.groupby("cancer_type").size()
                f.write("各癌症类型的突变记录数:\n")
                for cancer_type, count in mutation_stats.sort_values(
                    ascending=False
                ).items():
                    f.write(f"  {cancer_type}: {count}\n")

        print(f"网络分析报告已保存到: {save_path}")


def main():
    """主函数 - 演示分析流程"""
    # 创建分析器
    analyzer = TP53NetworkAnalyzer()

    try:
        # 1. 加载数据
        print("步骤1: 加载数据...")
        analyzer.load_all_data()

        # 2. 提取相互作用和突变信息
        print("\n步骤2: 提取分子相互作用和突变信息...")
        interactions, mutations = analyzer.analyze_all_data()

        # 3. 构建网络
        print("\n步骤3: 构建调控网络...")
        networks = analyzer.build_networks(min_evidence=3)

        # 4. 计算网络指标
        print("\n步骤4: 计算网络指标...")
        metrics = analyzer.calculate_network_metrics()

        # 5. 可视化
        print("\n步骤5: 可视化网络...")
        if "global" in networks and len(networks["global"].nodes()) > 0:
            analyzer.visualize_network("global", "tp53_global_network.png")

        # 可视化几个主要癌症类型的网络
        major_cancers = [
            "Hepatocellular Carcinoma",
            "Lung Adenocarcinoma",
            "Head and Neck Squamous Cell Carcinoma",
        ]
        for cancer in major_cancers:
            if cancer in networks and len(networks[cancer].nodes()) > 0:
                analyzer.visualize_network(
                    cancer, f'tp53_{cancer.replace(" ", "_")}_network.png'
                )

        # 6. 生成报告
        print("\n步骤6: 生成分析报告...")
        analyzer.generate_network_report()

        print("\n分析完成！")

    except Exception as e:
        print(f"分析过程中出错: {e}")
        import traceback

        traceback.print_exc()


if __name__ == "__main__":
    main()
