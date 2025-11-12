'''
修改版: 爬取PanCancer数据库中TP53基因在不同癌症类型中的突变数据
网站: http://lit-evi.hzau.edu.cn/PanCancer
流程:
1. 访问网站主页，获取所有癌症类型列表（通过下载全部数据提取）
2. 下载每种癌症类型的TP53数据，保存为单独文件
3. 生成汇总报告
'''
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import requests
import json
import time
import pandas as pd
import os
import re
from urllib.parse import urlencode


class PanCancerSpiderImproved:
    def __init__(self):
        self.base_url = "http://lit-evi.hzau.edu.cn/PanCancer"
        self.session = requests.Session()
        self.headers = {
            "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/91.0.4472.124 Safari/537.36",
            "Accept": "application/json, text/plain, */*",
            "Accept-Language": "zh-CN,zh;q=0.9,en;q=0.8",
            "X-Requested-With": "XMLHttpRequest",
            "Referer": "http://lit-evi.hzau.edu.cn/PanCancer/by-gene",
        }

    def get_all_cancer_data_and_extract_types(self, gene="TP53"):
        """通过下载所有数据来提取癌症类型列表"""
        print(f"正在下载所有 {gene} 相关数据以提取癌症类型...")

        api_url = f"{self.base_url}/data_download"
        params = {"query_gene": gene}

        try:
            response = self.session.get(
                api_url, params=params, headers=self.headers, timeout=30
            )

            if response.status_code == 200 and len(response.text) > 100:
                print(f"成功下载数据，大小: {len(response.text)} 字符")

                # 解析数据提取癌症类型
                cancer_types = self.extract_cancer_types_from_data(response.text)

                # 同时保存原始数据
                self.save_raw_data(response.text, gene)

                return cancer_types, response.text
            else:
                print(f"数据下载失败: {response.status_code}")
                return [], None

        except Exception as e:
            print(f"下载数据时出错: {e}")
            return [], None

    def extract_cancer_types_from_data(self, data_text):
        """从下载的数据中提取癌症类型"""
        lines = data_text.strip().split("\n")
        cancer_types = set()

        # 跳过标题行，从第二行开始
        for line in lines[1:]:
            if line.strip():
                parts = line.split("\t")
                if len(parts) >= 1:
                    cancer_type = parts[0].strip()
                    if cancer_type and cancer_type != "Cancer":
                        cancer_types.add(cancer_type)

        cancer_types_list = sorted(list(cancer_types))
        print(f"从数据中提取到 {len(cancer_types_list)} 种癌症类型")

        return cancer_types_list

    def save_raw_data(self, data_text, gene):
        """保存原始数据"""
        os.makedirs("pancancer_data", exist_ok=True)
        filename = f"pancancer_data/all_{gene}_data_raw.tsv"

        with open(filename, "w", encoding="utf-8") as f:
            f.write(data_text)

        print(f"原始数据已保存到: {filename}")

    def download_specific_cancer_data(self, cancer_type, gene="TP53"):
        """下载特定癌症类型的数据"""
        api_url = f"{self.base_url}/data_download"
        params = {"query_gene": gene, "cancer_type": cancer_type}

        try:
            print(f"正在下载 {cancer_type} - {gene} 的数据...")

            response = self.session.get(
                api_url, params=params, headers=self.headers, timeout=30
            )

            if response.status_code == 200:
                return response.text
            else:
                print(f"下载失败: {response.status_code}")
                return None

        except Exception as e:
            print(f"下载 {cancer_type} 时出错: {e}")
            return None

    def split_all_data_by_cancer_type(self, all_data_text, cancer_types):
        """将所有数据按癌症类型分割"""
        lines = all_data_text.strip().split("\n")
        header = lines[0]  # 保存标题行

        # 按癌症类型分组数据
        cancer_data = {}
        for cancer_type in cancer_types:
            cancer_data[cancer_type] = [header]  # 每个癌症类型都包含标题行

        # 分配数据行
        for line in lines[1:]:
            if line.strip():
                parts = line.split("\t")
                if len(parts) >= 1:
                    line_cancer_type = parts[0].strip()
                    if line_cancer_type in cancer_data:
                        cancer_data[line_cancer_type].append(line)

        return cancer_data

    def save_cancer_specific_data(self, cancer_data_dict, gene="TP53"):
        """保存每个癌症类型的单独数据文件"""
        os.makedirs("pancancer_data", exist_ok=True)
        saved_files = {}

        for cancer_type, data_lines in cancer_data_dict.items():
            if len(data_lines) > 1:  # 除了标题行还有数据
                filename = (
                    f"pancancer_data/{cancer_type.replace(' ', '_')}_{gene}_data.csv"
                )

                try:
                    with open(filename, "w", encoding="utf-8") as f:
                        for line in data_lines:
                            f.write(line + "\n")

                    saved_files[cancer_type] = {
                        "filename": filename,
                        "record_count": len(data_lines) - 1,  # 减去标题行
                    }
                    print(
                        f"保存 {cancer_type}: {len(data_lines)-1} 条记录 -> {filename}"
                    )

                except Exception as e:
                    print(f"保存 {cancer_type} 数据时出错: {e}")
            else:
                print(f"跳过 {cancer_type}: 没有数据")

        return saved_files

    def generate_summary_report(self, saved_files, gene="TP53"):
        """生成汇总报告"""
        report_file = f"pancancer_data/summary_report_{gene}.txt"

        with open(report_file, "w", encoding="utf-8") as f:
            f.write(f"PanCancer数据下载汇总报告 - {gene}\n")
            f.write("=" * 60 + "\n")
            f.write(f"下载时间: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"总癌症类型数: {len(saved_files)}\n")
            f.write(
                f"总记录数: {sum(info['record_count'] for info in saved_files.values())}\n"
            )
            f.write("\n详细信息:\n")
            f.write("-" * 60 + "\n")

            # 按记录数排序
            sorted_files = sorted(
                saved_files.items(), key=lambda x: x[1]["record_count"], reverse=True
            )

            for cancer_type, info in sorted_files:
                f.write(f"{cancer_type}:\n")
                f.write(f"  记录数: {info['record_count']}\n")
                f.write(f"  文件: {info['filename']}\n")
                f.write("\n")

        print(f"汇总报告已保存到: {report_file}")

    def run_complete_download(self, gene="TP53"):
        """执行完整的下载流程"""
        print(f"开始完整下载流程 - 基因: {gene}")
        print("=" * 50)

        # 步骤1: 下载所有数据并提取癌症类型
        cancer_types, all_data = self.get_all_cancer_data_and_extract_types(gene)

        if not cancer_types or not all_data:
            print("无法获取癌症类型列表，程序终止")
            return None

        print(f"\n找到 {len(cancer_types)} 种癌症类型:")
        for i, ct in enumerate(cancer_types[:10], 1):
            print(f"  {i}. {ct}")
        if len(cancer_types) > 10:
            print(f"  ... 还有 {len(cancer_types)-10} 种")

        # 步骤2: 分割数据
        print(f"\n正在按癌症类型分割数据...")
        cancer_data_dict = self.split_all_data_by_cancer_type(all_data, cancer_types)

        # 步骤3: 保存各个癌症类型的数据
        print(f"\n正在保存各癌症类型的数据文件...")
        saved_files = self.save_cancer_specific_data(cancer_data_dict, gene)

        # 步骤4: 生成报告
        print(f"\n正在生成汇总报告...")
        self.generate_summary_report(saved_files, gene)

        print(f"\n下载完成! 成功处理 {len(saved_files)} 种癌症类型")
        return {
            "cancer_types": cancer_types,
            "saved_files": saved_files,
            "total_records": sum(info["record_count"] for info in saved_files.values()),
        }

    def verify_existing_data(self):
        """验证已存在的数据文件"""
        if not os.path.exists("pancancer_data"):
            print("pancancer_data目录不存在")
            return []

        existing_files = []
        for filename in os.listdir("pancancer_data"):
            if filename.endswith("_TP53_data.csv"):
                filepath = os.path.join("pancancer_data", filename)
                try:
                    with open(filepath, "r", encoding="utf-8") as f:
                        lines = f.readlines()
                        record_count = len(lines) - 1  # 减去标题行

                    cancer_type = filename.replace("_TP53_data.csv", "").replace(
                        "_", " "
                    )
                    existing_files.append(
                        {
                            "cancer_type": cancer_type,
                            "filename": filename,
                            "record_count": record_count,
                        }
                    )
                except Exception as e:
                    print(f"读取文件 {filename} 时出错: {e}")

        if existing_files:
            print(f"找到 {len(existing_files)} 个已存在的数据文件:")
            for file_info in existing_files[:5]:
                print(
                    f"  {file_info['cancer_type']}: {file_info['record_count']} 条记录"
                )
            if len(existing_files) > 5:
                print(f"  ... 还有 {len(existing_files)-5} 个文件")

        return existing_files


if __name__ == "__main__":
    spider = PanCancerSpiderImproved()

    print("PanCancer数据下载工具 - 改进版")
    print("=" * 50)

    # 首先检查已存在的数据
    existing_files = spider.verify_existing_data()

    if existing_files:
        print(f"\n检测到已存在 {len(existing_files)} 个数据文件")
        choice = input("是否重新下载? (y/n): ").lower().strip()
        if choice != "y":
            print("程序结束")
            exit()

    # 执行完整下载
    result = spider.run_complete_download("TP53")

    if result:
        print(f"\n=== 下载成功 ===")
        print(f"癌症类型数: {len(result['cancer_types'])}")
        print(f"总记录数: {result['total_records']}")
        print(f"生成文件数: {len(result['saved_files'])}")

        # 显示前几个数据量最多的癌症类型
        sorted_files = sorted(
            result["saved_files"].items(),
            key=lambda x: x[1]["record_count"],
            reverse=True,
        )

        print(f"\n数据量最多的前5种癌症类型:")
        for i, (cancer_type, info) in enumerate(sorted_files[:5], 1):
            print(f"  {i}. {cancer_type}: {info['record_count']} 条记录")
    else:
        print("下载失败!")
