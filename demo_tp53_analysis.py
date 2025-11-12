#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TP53网络分析演示脚本
展示核心的文本挖掘和网络构建功能
"""

import pandas as pd
import re
import os
from collections import defaultdict, Counter


class TP53NetworkDemo:
    """TP53网络分析演示类"""

    def __init__(self):
        self.gene_patterns = self._setup_gene_patterns()
        self.interaction_patterns = self._setup_interaction_patterns()
        self.mutation_patterns = self._setup_mutation_patterns()

    def _setup_gene_patterns(self):
        """设置基因识别模式"""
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
            "BRCA1",
            "BRCA2",
            "MYC",
            "RB1",
            "E2F1",
            "CCND1",
            "CDK2",
            "EGFR",
            "PI3K",
            "AKT",
            "NF-kappaB",
            "STAT3",
            "VEGF",
            "PTEN",
            "KRAS",
            "TGF-beta",
        ]

        gene_aliases = {
            "p53": "TP53",
            "p21": "CDKN1A",
            "NF-kappaB": "NFKB1",
            "TGF-beta": "TGFB1",
        }

        return {"known_genes": known_genes, "aliases": gene_aliases}

    def _setup_interaction_patterns(self):
        """设置相互作用识别模式"""
        patterns = {
            "activation": [
                r"(\w+)\s+(?:activat|induc|upregulat|stimulat|promot|enhanc|trigger)\w*\s+(\w+)",
            ],
            "inhibition": [
                r"(\w+)\s+(?:inhibit|suppress|repress|downregulat|reduc|block|prevent)\w*\s+(\w+)",
            ],
            "binding": [
                r"(\w+)\s+(?:bind|interact|associat)\w*\s+(?:with\s+)?(\w+)",
            ],
            "regulation": [
                r"(\w+)\s+(?:regulat|control|modulat|affect)\w*\s+(\w+)",
            ],
        }

        compiled_patterns = {}
        for interaction_type, pattern_list in patterns.items():
            compiled_patterns[interaction_type] = [
                re.compile(p, re.IGNORECASE) for p in pattern_list
            ]

        return compiled_patterns

    def _setup_mutation_patterns(self):
        """设置突变识别模式"""
        return {
            "general_mutation": re.compile(r"(\w+)\s+mutat\w*", re.IGNORECASE),
            "specific_mutation": re.compile(r"([A-Z]\d+[A-Z])", re.IGNORECASE),
            "hotspot_mutation": re.compile(
                r"(R175H|G245S|R248Q|R248W|R249S|R273C|R273H|R282W)", re.IGNORECASE
            ),
        }

    def extract_genes_from_text(self, text):
        """从文本中提取基因"""
        genes = set()

        # 查找已知基因
        for gene in self.gene_patterns["known_genes"]:
            if re.search(r"\b" + re.escape(gene) + r"\b", text, re.IGNORECASE):
                # 标准化基因名
                standard_gene = self.gene_patterns["aliases"].get(
                    gene.lower(), gene.upper()
                )
                genes.add(standard_gene)

        return list(genes)

    def extract_interactions_from_text(self, text):
        """从文本中提取相互作用"""
        interactions = []
        genes_in_text = self.extract_genes_from_text(text)

        if "TP53" not in genes_in_text:
            return interactions

        for interaction_type, patterns in self.interaction_patterns.items():
            for pattern in patterns:
                matches = pattern.findall(text)
                for match in matches:
                    if len(match) >= 2:
                        gene1 = self._standardize_gene_name(match[0])
                        gene2 = self._standardize_gene_name(match[1])

                        if gene1 and gene2 and gene1 != gene2:
                            if gene1 in genes_in_text or gene2 in genes_in_text:
                                interactions.append(
                                    {
                                        "source": gene1,
                                        "target": gene2,
                                        "type": interaction_type,
                                        "evidence": text[:100] + "...",
                                    }
                                )

        return interactions

    def extract_mutations_from_text(self, text):
        """从文本中提取突变信息"""
        mutations = []

        # 一般突变
        general_matches = self.mutation_patterns["general_mutation"].findall(text)
        for gene in general_matches:
            gene = self._standardize_gene_name(gene)
            if gene:
                mutations.append(
                    {
                        "gene": gene,
                        "type": "general",
                        "detail": "",
                        "evidence": text[:100] + "...",
                    }
                )

        # 特异性突变
        specific_matches = self.mutation_patterns["specific_mutation"].findall(text)
        for mutation in specific_matches:
            mutations.append(
                {
                    "gene": "TP53",
                    "type": "specific",
                    "detail": mutation,
                    "evidence": text[:100] + "...",
                }
            )

        # 热点突变
        hotspot_matches = self.mutation_patterns["hotspot_mutation"].findall(text)
        for mutation in hotspot_matches:
            mutations.append(
                {
                    "gene": "TP53",
                    "type": "hotspot",
                    "detail": mutation,
                    "evidence": text[:100] + "...",
                }
            )

        return mutations

    def _standardize_gene_name(self, gene_name):
        """标准化基因名称"""
        if not gene_name or len(gene_name) < 2:
            return None

        gene_name = gene_name.strip().upper()

        # 排除常见非基因词汇
        excluded = {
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
        }
        if gene_name in excluded or len(gene_name) < 3:
            return None

        return gene_name

    def analyze_sample_data(self, data_file):
        """分析样本数据"""
        if not os.path.exists(data_file):
            print(f"文件 {data_file} 不存在")
            return None, None

        # 读取数据
        df = pd.read_csv(data_file, sep="\t", encoding="utf-8")
        print(f"加载了 {len(df)} 条记录")

        all_interactions = []
        all_mutations = []

        # 处理每条记录
        for idx, row in df.iterrows():
            if idx % 50 == 0:
                print(f"处理进度: {idx}/{len(df)}")

            text = row["Sentence"]

            # 提取相互作用
            interactions = self.extract_interactions_from_text(text)
            for interaction in interactions:
                interaction["cancer_type"] = row["Cancer"]
                interaction["pmid"] = row["PMID"]
            all_interactions.extend(interactions)

            # 提取突变
            mutations = self.extract_mutations_from_text(text)
            for mutation in mutations:
                mutation["cancer_type"] = row["Cancer"]
                mutation["pmid"] = row["PMID"]
            all_mutations.extend(mutations)

        return pd.DataFrame(all_interactions), pd.DataFrame(all_mutations)

    def build_simple_network(self, interactions_df, min_evidence=2):
        """构建简单网络"""
        if len(interactions_df) == 0:
            return {}

        # 统计边的证据数量
        edge_counts = (
            interactions_df.groupby(["source", "target", "type"])
            .size()
            .reset_index(name="count")
        )

        # 构建网络字典
        network = defaultdict(list)
        edge_details = {}

        for _, row in edge_counts.iterrows():
            if row["count"] >= min_evidence:
                source, target = row["source"], row["target"]
                network[source].append(target)
                edge_details[(source, target)] = {
                    "type": row["type"],
                    "evidence_count": row["count"],
                }

        return dict(network), edge_details

    def analyze_network_statistics(self, network, edge_details):
        """分析网络统计信息"""
        # 基本统计
        nodes = set()
        edges = 0

        for source, targets in network.items():
            nodes.add(source)
            nodes.update(targets)
            edges += len(targets)

        # TP53相关统计
        tp53_targets = network.get("TP53", [])
        tp53_regulators = [
            source for source, targets in network.items() if "TP53" in targets
        ]

        # 度分布
        out_degrees = {node: len(targets) for node, targets in network.items()}
        in_degrees = defaultdict(int)
        for source, targets in network.items():
            for target in targets:
                in_degrees[target] += 1

        stats = {
            "nodes": len(nodes),
            "edges": edges,
            "density": edges / (len(nodes) * (len(nodes) - 1)) if len(nodes) > 1 else 0,
            "tp53_targets": len(tp53_targets),
            "tp53_regulators": len(tp53_regulators),
            "avg_out_degree": (
                sum(out_degrees.values()) / len(out_degrees) if out_degrees else 0
            ),
            "max_out_degree": max(out_degrees.values()) if out_degrees else 0,
            "top_hubs": sorted(out_degrees.items(), key=lambda x: x[1], reverse=True)[
                :5
            ],
        }

        return stats

    def print_analysis_results(self, interactions_df, mutations_df, network_stats):
        """打印分析结果"""
        print("\n" + "=" * 60)
        print("TP53网络分析结果")
        print("=" * 60)

        # 相互作用统计
        print(f"\n1. 相互作用分析:")
        print(f"   总相互作用数: {len(interactions_df)}")
        if len(interactions_df) > 0:
            interaction_types = interactions_df["type"].value_counts()
            for int_type, count in interaction_types.items():
                print(f"   {int_type}: {count}")

        # 突变统计
        print(f"\n2. 突变分析:")
        print(f"   总突变记录数: {len(mutations_df)}")
        if len(mutations_df) > 0:
            mutation_types = mutations_df["type"].value_counts()
            for mut_type, count in mutation_types.items():
                print(f"   {mut_type}: {count}")

            if "hotspot" in mutations_df["type"].values:
                hotspots = mutations_df[mutations_df["type"] == "hotspot"][
                    "detail"
                ].value_counts()
                print("   热点突变:")
                for hotspot, count in hotspots.items():
                    print(f"     {hotspot}: {count}")

        # 网络统计
        print(f"\n3. 网络拓扑:")
        print(f"   节点数: {network_stats['nodes']}")
        print(f"   边数: {network_stats['edges']}")
        print(f"   网络密度: {network_stats['density']:.4f}")
        print(f"   TP53调控目标数: {network_stats['tp53_targets']}")
        print(f"   TP53上游调控因子数: {network_stats['tp53_regulators']}")
        print(f"   平均出度: {network_stats['avg_out_degree']:.2f}")

        print(f"\n4. 关键节点 (Top 5):")
        for node, degree in network_stats["top_hubs"]:
            print(f"   {node}: {degree} 个调控目标")


def demo_analysis():
    """演示分析流程"""
    print("TP53调控网络分析演示")
    print("=" * 50)

    # 创建分析器
    demo = TP53NetworkDemo()

    # 指定数据文件（用户可以修改这个路径）
    data_file = "pancancer_data/all_TP53_data_raw.tsv"

    if not os.path.exists(data_file):
        print(f"数据文件 {data_file} 不存在")
        print("请确保数据文件路径正确")
        return

    try:
        # 1. 提取相互作用和突变
        print("\n步骤1: 提取分子相互作用和突变信息...")
        interactions_df, mutations_df = demo.analyze_sample_data(data_file)

        if interactions_df is None:
            print("数据处理失败")
            return

        # 2. 构建网络
        print("\n步骤2: 构建调控网络...")
        network, edge_details = demo.build_simple_network(
            interactions_df, min_evidence=2
        )

        # 3. 分析网络统计
        print("\n步骤3: 计算网络统计指标...")
        network_stats = demo.analyze_network_statistics(network, edge_details)

        # 4. 输出结果
        print("\n步骤4: 输出分析结果...")
        demo.print_analysis_results(interactions_df, mutations_df, network_stats)

        # 5. 保存结果
        print("\n步骤5: 保存分析结果...")
        if len(interactions_df) > 0:
            interactions_df.to_csv(
                "interactions.csv", index=False, encoding="utf-8"
            )
            print("   相互作用数据已保存到: interactions.csv")

        if len(mutations_df) > 0:
            mutations_df.to_csv("mutations.csv", index=False, encoding="utf-8")
            print("   突变数据已保存到: mutations.csv")

        # 保存网络信息
        with open("demo_network.txt", "w", encoding="utf-8") as f:
            f.write("TP53调控网络演示结果\n")
            f.write("=" * 30 + "\n\n")

            f.write("网络统计:\n")
            for key, value in network_stats.items():
                if key != "top_hubs":
                    f.write(f"  {key}: {value}\n")

            f.write("\n网络边列表:\n")
            for (source, target), details in edge_details.items():
                f.write(
                    f"  {source} -> {target} ({details['type']}, 证据数: {details['evidence_count']})\n"
                )

        print("   网络信息已保存到: demo_network.txt")

        print("\n演示完成！")

    except Exception as e:
        print(f"分析过程中出错: {e}")
        import traceback

        traceback.print_exc()


if __name__ == "__main__":
    demo_analysis()
