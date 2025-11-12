#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TP53网络可视化增强模块
提供更丰富的网络可视化和统计分析功能

静态图表: 网络统计、相互作用热图、突变分析
交互式可视化: 基于Plotly的Web交互网络
比较分析: 多癌症类型的网络特征比较
雷达图分析: 网络拓扑特征的多维比较
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx
from matplotlib.patches import FancyBboxPatch
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
import warnings
import os

warnings.filterwarnings("ignore")

# 设置绘图样式
plt.style.use("seaborn-v0_8")
sns.set_palette("husl")

# 设置中文字体
plt.rcParams["font.sans-serif"] = ["SimHei", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

class NetworkVisualizer:
    """网络可视化增强类"""

    def __init__(self, analyzer):
        self.analyzer = analyzer
        self.color_schemes = {
            "interaction_types": {
                "activation": "#2E8B57",  # 海绿色
                "inhibition": "#DC143C",  # 深红色
                "binding": "#4169E1",  # 皇家蓝
                "phosphorylation": "#FF8C00",  # 深橙色
                "regulation": "#708090",  # 石板灰
            },
            "node_types": {
                "TP53": "#FF0000",  # 红色（核心）
                "high_degree": "#FFA500",  # 橙色（高度节点）
                "medium_degree": "#87CEEB",  # 天蓝色（中度节点）
                "low_degree": "#F0F8FF",  # 爱丽丝蓝（低度节点）
            },
        }

    def plot_network_statistics(self, save_path="network_statistics.png"):
        """绘制网络统计图表"""
        if not self.analyzer.network_stats:
            print("请先运行网络分析")
            return

        # 准备数据
        stats_data = []
        for network_name, stats in self.analyzer.network_stats.items():
            stats_data.append(
                {
                    "Network": network_name,
                    "Nodes": stats["nodes"],
                    "Edges": stats["edges"],
                    "Density": stats["density"],
                    "Clustering": stats["avg_clustering"],
                }
            )

        df_stats = pd.DataFrame(stats_data)

        # 创建子图
        fig, axes = plt.subplots(2, 2, figsize=(16, 12))
        fig.suptitle("TP53调控网络统计分析", fontsize=16, fontweight="bold")

        # 1. 节点数和边数
        ax1 = axes[0, 0]
        x_pos = np.arange(len(df_stats))
        width = 0.35

        bars1 = ax1.bar(
            x_pos - width / 2,
            df_stats["Nodes"],
            width,
            label="节点数",
            alpha=0.8,
            color="steelblue",
        )
        ax2 = ax1.twinx()
        bars2 = ax2.bar(
            x_pos + width / 2,
            df_stats["Edges"],
            width,
            label="边数",
            alpha=0.8,
            color="coral",
        )

        ax1.set_xlabel("网络")
        ax1.set_ylabel("节点数", color="steelblue")
        ax2.set_ylabel("边数", color="coral")
        ax1.set_title("网络规模")
        ax1.set_xticks(x_pos)
        ax1.set_xticklabels(
            [
                name[:15] + "..." if len(name) > 15 else name
                for name in df_stats["Network"]
            ],
            rotation=45,
        )

        # 添加数值标签
        for bar in bars1:
            height = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{int(height)}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

        for bar in bars2:
            height = bar.get_height()
            ax2.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{int(height)}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

        # 2. 网络密度
        ax3 = axes[0, 1]
        bars3 = ax3.bar(
            df_stats["Network"], df_stats["Density"], alpha=0.8, color="lightgreen"
        )
        ax3.set_ylabel("网络密度")
        ax3.set_title("网络连接密度")
        ax3.set_xticklabels(
            [
                name[:10] + "..." if len(name) > 10 else name
                for name in df_stats["Network"]
            ],
            rotation=45,
        )

        for bar in bars3:
            height = bar.get_height()
            ax3.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{height:.3f}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

        # 3. 聚类系数
        ax4 = axes[1, 0]
        bars4 = ax4.bar(
            df_stats["Network"], df_stats["Clustering"], alpha=0.8, color="mediumpurple"
        )
        ax4.set_ylabel("平均聚类系数")
        ax4.set_title("网络聚类特征")
        ax4.set_xticklabels(
            [
                name[:10] + "..." if len(name) > 10 else name
                for name in df_stats["Network"]
            ],
            rotation=45,
        )

        for bar in bars4:
            height = bar.get_height()
            ax4.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{height:.3f}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

        # 4. TP53相关统计
        ax5 = axes[1, 1]
        tp53_data = []
        tp53_networks = []
        for network_name, stats in self.analyzer.network_stats.items():
            if "tp53_targets" in stats and "tp53_regulators" in stats:
                tp53_data.append(
                    [len(stats["tp53_targets"]), len(stats["tp53_regulators"])]
                )
                tp53_networks.append(
                    network_name[:10] + "..."
                    if len(network_name) > 10
                    else network_name
                )

        if tp53_data:
            tp53_df = pd.DataFrame(
                tp53_data, columns=["调控目标", "上游调控"], index=tp53_networks
            )
            tp53_df.plot(kind="bar", ax=ax5, alpha=0.8)
            ax5.set_title("TP53调控关系")
            ax5.set_ylabel("基因数量")
            ax5.legend()
            ax5.tick_params(axis="x", rotation=45)

        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"网络统计图表已保存到: {save_path}")
        plt.show()

    def plot_interaction_heatmap(self, save_path="interaction_heatmap.png"):
        """绘制相互作用类型热图"""
        if len(self.analyzer.interactions) == 0:
            print("没有相互作用数据")
            return

        # 创建相互作用矩阵
        interaction_matrix = (
            self.analyzer.interactions.groupby(["cancer_type", "interaction_type"])
            .size()
            .unstack(fill_value=0)
        )

        plt.figure(figsize=(12, 8))
        sns.heatmap(
            interaction_matrix,
            annot=True,
            fmt="d",
            cmap="YlOrRd",
            cbar_kws={"label": "相互作用数量"},
        )
        plt.title("不同癌症类型中的TP53相互作用模式", fontsize=14, fontweight="bold")
        plt.xlabel("相互作用类型")
        plt.ylabel("癌症类型")
        plt.xticks(rotation=45)
        plt.yticks(rotation=0)

        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"相互作用热图已保存到: {save_path}")
        plt.show()

    def plot_mutation_analysis(self, save_path="mutation_analysis.png"):
        """绘制突变分析图表"""
        if len(self.analyzer.mutations) == 0:
            print("没有突变数据")
            return

        fig, axes = plt.subplots(2, 2, figsize=(16, 12))
        fig.suptitle("TP53突变分析", fontsize=16, fontweight="bold")

        # 1. 按癌症类型的突变频率
        ax1 = axes[0, 0]
        mutation_by_cancer = (
            self.analyzer.mutations["cancer_type"].value_counts().head(10)
        )
        bars1 = ax1.bar(
            range(len(mutation_by_cancer)),
            mutation_by_cancer.values,
            alpha=0.8,
            color="lightcoral",
        )
        ax1.set_xlabel("癌症类型")
        ax1.set_ylabel("突变记录数")
        ax1.set_title("各癌症类型的TP53突变频率")
        ax1.set_xticks(range(len(mutation_by_cancer)))
        ax1.set_xticklabels(
            [
                name[:15] + "..." if len(name) > 15 else name
                for name in mutation_by_cancer.index
            ],
            rotation=45,
        )

        for i, bar in enumerate(bars1):
            height = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{int(height)}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

        # 2. 突变类型分布
        ax2 = axes[0, 1]
        mutation_types = self.analyzer.mutations["mutation_type"].value_counts()
        colors = plt.cm.Set3(np.linspace(0, 1, len(mutation_types)))
        wedges, texts, autotexts = ax2.pie(
            mutation_types.values,
            labels=mutation_types.index,
            autopct="%1.1f%%",
            colors=colors,
        )
        ax2.set_title("突变类型分布")

        # 3. 热点突变分析
        ax3 = axes[1, 0]
        hotspot_mutations = self.analyzer.mutations[
            self.analyzer.mutations["mutation_type"] == "hotspot"
        ]
        if len(hotspot_mutations) > 0:
            hotspot_counts = hotspot_mutations["mutation_detail"].value_counts()
            bars3 = ax3.bar(
                hotspot_counts.index, hotspot_counts.values, alpha=0.8, color="gold"
            )
            ax3.set_xlabel("热点突变")
            ax3.set_ylabel("出现次数")
            ax3.set_title("TP53热点突变分布")
            ax3.tick_params(axis="x", rotation=45)

            for bar in bars3:
                height = bar.get_height()
                ax3.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    height,
                    f"{int(height)}",
                    ha="center",
                    va="bottom",
                    fontsize=8,
                )
        else:
            ax3.text(
                0.5,
                0.5,
                "未检测到热点突变",
                ha="center",
                va="center",
                transform=ax3.transAxes,
            )
            ax3.set_title("TP53热点突变分布")

        # 4. 突变与癌症类型的关联
        ax4 = axes[1, 1]
        if len(hotspot_mutations) > 0:
            mutation_cancer_crosstab = pd.crosstab(
                hotspot_mutations["mutation_detail"], hotspot_mutations["cancer_type"]
            )
            sns.heatmap(
                mutation_cancer_crosstab,
                annot=True,
                fmt="d",
                cmap="Blues",
                ax=ax4,
                cbar_kws={"label": "出现次数"},
            )
            ax4.set_title("热点突变在不同癌症中的分布")
            ax4.set_xlabel("癌症类型")
            ax4.set_ylabel("热点突变")
        else:
            ax4.text(
                0.5,
                0.5,
                "无足够数据绘制热图",
                ha="center",
                va="center",
                transform=ax4.transAxes,
            )

        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"突变分析图表已保存到: {save_path}")
        plt.show()

    def plot_network_comparison(
        self, cancer_types=None, save_path="network_comparison.png"
    ):
        """比较不同癌症类型的网络特征"""
        if cancer_types is None:
            # 选择前5个最大的网络
            network_sizes = [
                (name, len(net.nodes()))
                for name, net in self.analyzer.networks.items()
                if name != "global" and len(net.nodes()) > 0
            ]
            network_sizes.sort(key=lambda x: x[1], reverse=True)
            cancer_types = [name for name, _ in network_sizes[:5]]

        if len(cancer_types) == 0:
            print("没有足够的网络数据进行比较")
            return

        # 准备比较数据
        comparison_data = []
        for cancer_type in cancer_types:
            if (
                cancer_type in self.analyzer.networks
                and cancer_type in self.analyzer.network_stats
            ):
                net = self.analyzer.networks[cancer_type]
                stats = self.analyzer.network_stats[cancer_type]

                comparison_data.append(
                    {
                        "Cancer Type": (
                            cancer_type[:20] + "..."
                            if len(cancer_type) > 20
                            else cancer_type
                        ),
                        "Nodes": stats["nodes"],
                        "Edges": stats["edges"],
                        "Density": stats["density"],
                        "Clustering": stats["avg_clustering"],
                        "TP53 Targets": len(stats.get("tp53_targets", [])),
                        "TP53 Regulators": len(stats.get("tp53_regulators", [])),
                    }
                )

        if not comparison_data:
            print("没有有效的比较数据")
            return

        df_comparison = pd.DataFrame(comparison_data)

        # 创建雷达图
        fig, axes = plt.subplots(1, 2, figsize=(16, 8))

        # 雷达图1: 网络拓扑特征
        ax1 = axes[0]
        categories = ["Nodes", "Edges", "Density", "Clustering"]

        # 标准化数据用于雷达图
        radar_data = df_comparison[categories].copy()
        for col in categories:
            radar_data[col] = (radar_data[col] - radar_data[col].min()) / (
                radar_data[col].max() - radar_data[col].min() + 1e-8
            )

        angles = np.linspace(0, 2 * np.pi, len(categories), endpoint=False).tolist()
        angles += angles[:1]  # 闭合

        ax1 = plt.subplot(121, projection="polar")
        colors = plt.cm.tab10(np.linspace(0, 1, len(cancer_types)))

        for i, (idx, row) in enumerate(radar_data.iterrows()):
            values = row.tolist()
            values += values[:1]  # 闭合
            ax1.plot(
                angles,
                values,
                "o-",
                linewidth=2,
                label=df_comparison.iloc[i]["Cancer Type"],
                color=colors[i],
            )
            ax1.fill(angles, values, alpha=0.1, color=colors[i])

        ax1.set_xticks(angles[:-1])
        ax1.set_xticklabels(categories)
        ax1.set_title("网络拓扑特征比较", fontsize=12, fontweight="bold", pad=20)
        ax1.legend(loc="upper right", bbox_to_anchor=(1.3, 1.0))

        # 柱状图: TP53相关特征
        ax2 = axes[1]
        x_pos = np.arange(len(df_comparison))
        width = 0.35

        bars1 = ax2.bar(
            x_pos - width / 2,
            df_comparison["TP53 Targets"],
            width,
            label="TP53调控目标",
            alpha=0.8,
            color="steelblue",
        )
        bars2 = ax2.bar(
            x_pos + width / 2,
            df_comparison["TP53 Regulators"],
            width,
            label="TP53上游调控",
            alpha=0.8,
            color="coral",
        )

        ax2.set_xlabel("癌症类型")
        ax2.set_ylabel("基因数量")
        ax2.set_title("TP53调控关系比较")
        ax2.set_xticks(x_pos)
        ax2.set_xticklabels(df_comparison["Cancer Type"], rotation=45)
        ax2.legend()

        # 添加数值标签
        for bars in [bars1, bars2]:
            for bar in bars:
                height = bar.get_height()
                ax2.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    height,
                    f"{int(height)}",
                    ha="center",
                    va="bottom",
                    fontsize=8,
                )

        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"网络比较图表已保存到: {save_path}")
        plt.show()

    def create_interactive_network(
        self, network_name="global", save_path="interactive_network.html"
    ):
        """创建交互式网络图"""
        if network_name not in self.analyzer.networks:
            print(f"网络 {network_name} 不存在")
            return

        G = self.analyzer.networks[network_name]
        if len(G.nodes()) == 0:
            print(f"网络 {network_name} 为空")
            return

        # 使用spring layout计算位置
        pos = nx.spring_layout(G, k=3, iterations=50)

        # 准备节点数据
        node_x = []
        node_y = []
        node_text = []
        node_color = []
        node_size = []

        for node in G.nodes():
            x, y = pos[node]
            node_x.append(x)
            node_y.append(y)

            degree = G.degree(node)
            node_text.append(f"{node}<br>度数: {degree}")

            if node == "TP53":
                node_color.append("#FF0000")
                node_size.append(30)
            elif degree > 5:
                node_color.append("#FFA500")
                node_size.append(20)
            else:
                node_color.append("#87CEEB")
                node_size.append(15)

        # 准备边数据
        edge_x = []
        edge_y = []
        edge_text = []

        for edge in G.edges():
            x0, y0 = pos[edge[0]]
            x1, y1 = pos[edge[1]]
            edge_x.extend([x0, x1, None])
            edge_y.extend([y0, y1, None])

            edge_data = G[edge[0]][edge[1]]
            interaction_type = edge_data.get("interaction_type", "unknown")
            evidence_count = edge_data.get("evidence_count", 1)
            edge_text.append(
                f"{edge[0]} → {edge[1]}<br>类型: {interaction_type}<br>证据数: {evidence_count}"
            )

        # 创建plotly图形
        fig = go.Figure()

        # 添加边
        fig.add_trace(
            go.Scatter(
                x=edge_x,
                y=edge_y,
                line=dict(width=1, color="#888"),
                hoverinfo="none",
                mode="lines",
            )
        )

        # 添加节点
        fig.add_trace(
            go.Scatter(
                x=node_x,
                y=node_y,
                mode="markers+text",
                marker=dict(
                    size=node_size, color=node_color, line=dict(width=2, color="white")
                ),
                text=[node for node in G.nodes()],
                textposition="middle center",
                hovertext=node_text,
                hoverinfo="text",
            )
        )

        fig.update_layout(
            title=dict(
                text=f"TP53调控网络 - {network_name}",
                font=dict(size=16)
            ),
            showlegend=False,
            hovermode="closest",
            margin=dict(b=20, l=5, r=5, t=40),
            annotations=[
                dict(
                    text="",
                    showarrow=False,
                    xref="paper",
                    yref="paper",
                    x=0.005,
                    y=-0.002,
                    xanchor="left",
                    yanchor="bottom",
                    font=dict(color="#000000", size=12),
                )
            ],
            xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        )

        fig.write_html(save_path)
        print(f"交互式网络图已保存到: {save_path}")
        return fig


def run_comprehensive_analysis():
    """运行综合网络分析"""
    from tp53_network_analyzer import TP53NetworkAnalyzer

    print("开始综合TP53网络分析...")

    # 创建分析器
    analyzer = TP53NetworkAnalyzer()

    # 运行基础分析
    analyzer.load_all_data()
    analyzer.analyze_all_data()
    analyzer.build_networks(min_evidence=2)
    analyzer.calculate_network_metrics()

    # 创建可视化器
    visualizer = NetworkVisualizer(analyzer)

    # 生成各种可视化
    print("生成网络统计图表...")
    visualizer.plot_network_statistics("results/network_statistics.png")

    print("生成相互作用热图...")
    visualizer.plot_interaction_heatmap("results/interaction_heatmap.png")

    print("生成突变分析图表...")
    visualizer.plot_mutation_analysis("results/mutation_analysis.png")

    print("生成网络比较图表...")
    visualizer.plot_network_comparison(save_path="results/network_comparison.png")

    print("创建交互式网络...")
    visualizer.create_interactive_network(
        "global", "results/interactive_global_network.html"
    )

    print("综合分析完成！")


if __name__ == "__main__":
    # 创建结果目录
    os.makedirs("results", exist_ok=True)
    run_comprehensive_analysis()
