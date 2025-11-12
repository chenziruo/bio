'''
初版，已被修改improved_spider.py
爬取PanCancer数据库中TP53基因在不同癌症类型中的突变数据
网站: http://lit-evi.hzau.edu.cn/PanCancer
'''
import requests
import json
import time
import pandas as pd
from urllib.parse import urlencode
import os


class PanCancerSpider:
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

    def debug_website_structure(self):
        """调试网站结构，找出癌症类型的真实位置"""
        from bs4 import BeautifulSoup
        import json

        response = self.session.get(f"{self.base_url}/by-gene", headers=self.headers)
        soup = BeautifulSoup(response.text, "html.parser")

        print("=== 调试网站结构 ===")

        # 1. 查找所有选择框
        selects = soup.find_all("select")
        print(f"\n找到 {len(selects)} 个选择框:")
        for i, select in enumerate(selects):
            select_id = select.get("id", "无ID")
            select_name = select.get("name", "无name")
            select_class = select.get("class", "无class")
            print(
                f"  选择框 {i+1}: ID={select_id}, Name={select_name}, Class={select_class}"
            )

            options = select.find_all("option")
            print(f"    选项数量: {len(options)}")
            if options:
                for j, option in enumerate(options[:5]):
                    value = option.get("value", "")
                    text = option.get_text().strip()
                    print(f"      选项 {j+1}: value='{value}', text='{text}'")
                if len(options) > 5:
                    print(f"      ... 还有 {len(options)-5} 个选项")

        # 2. 查找包含"cancer"关键词的元素
        print(f"\n=== 搜索包含'cancer'关键词的元素 ===")
        cancer_elements = soup.find_all(
            text=lambda text: text and "cancer" in text.lower()
        )
        print(f"找到 {len(cancer_elements)} 个包含'cancer'的文本元素")
        for i, element in enumerate(cancer_elements[:10]):
            print(f"  {i+1}. {element.strip()}")

        # 3. 查找JavaScript中的数据
        print(f"\n=== 分析JavaScript代码 ===")
        scripts = soup.find_all("script")
        for i, script in enumerate(scripts):
            if script.string and (
                "cancer" in script.string.lower() or "type" in script.string.lower()
            ):
                content = script.string.strip()
                if len(content) > 100:  # 只显示较长的脚本
                    print(f"  脚本 {i+1} (前500字符): {content[:500]}...")
                else:
                    print(f"  脚本 {i+1}: {content}")

        # 4. 查找可能的API端点
        print(f"\n=== 查找可能的API端点 ===")
        api_patterns = ["data_download", "get_cancer", "cancer_list", "types", "ajax"]
        for script in scripts:
            if script.string:
                for pattern in api_patterns:
                    if pattern in script.string.lower():
                        print(f"  发现可能的API: {pattern}")

        # 5. 查找表单和输入元素
        print(f"\n=== 查找表单和输入元素 ===")
        forms = soup.find_all("form")
        print(f"找到 {len(forms)} 个表单")
        for i, form in enumerate(forms):
            form_id = form.get("id", "无ID")
            form_action = form.get("action", "无action")
            print(f"  表单 {i+1}: ID={form_id}, Action={form_action}")

        inputs = soup.find_all(["input", "select", "textarea"])
        print(f"找到 {len(inputs)} 个输入元素")
        for i, inp in enumerate(inputs):
            tag = inp.name
            inp_id = inp.get("id", "无ID")
            inp_name = inp.get("name", "无name")
            inp_type = inp.get("type", "无type")
            print(
                f"  输入 {i+1}: <{tag}> ID={inp_id}, Name={inp_name}, Type={inp_type}"
            )

        return soup

    def get_cancer_types(self):
        """从API数据中提取所有癌症类型"""
        print("正在通过API获取癌症类型列表...")

        # 方法1: 通过下载所有TP53数据来提取癌症类型
        api_url = f"{self.base_url}/data_download"
        params = {"query_gene": "TP53"}  # 只传基因参数，获取所有癌症类型的数据

        try:
            response = self.session.get(
                api_url, params=params, headers=self.headers, timeout=30
            )

            if response.status_code == 200 and len(response.text) > 100:
                print(f"成功获取数据，大小: {len(response.text)} 字符")

                # 从数据中提取癌症类型
                lines = response.text.strip().split("\n")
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
                print(f"从API数据中提取到 {len(cancer_types_list)} 种癌症类型")

                if cancer_types_list:
                    print("癌症类型列表:")
                    for i, cancer_type in enumerate(cancer_types_list[:10], 1):
                        print(f"  {i}. {cancer_type}")
                    if len(cancer_types_list) > 10:
                        print(f"  ... 还有 {len(cancer_types_list)-10} 种")

                return cancer_types_list

        except Exception as e:
            print(f"通过API获取癌症类型时出错: {e}")

        # 方法2: 如果API失败，使用默认列表
        print("API方法失败，使用默认癌症类型列表...")
        cancer_types = [
            "Head and Neck Squamous Cell Carcinoma",
            "Lung Squamous Cell Carcinoma",
            "Gastric Adenocarcinoma",
            "Hepatocellular Carcinoma",
            "Esophageal Carcinoma",
            "Acute Myeloid Leukemia",
            "Breast Ductal Carcinoma",
            "Colorectal Adenocarcinoma",
            "Kidney Clear Cell Carcinoma",
            "Lower Grade Glioma",
            "Lung Adenocarcinoma",
            "Prostate Adenocarcinoma",
            "Thyroid Papillary Carcinoma",
            "Bladder Urothelial Carcinoma",
            "Cervical Carcinoma",
            "Pancreatic Ductal Adenocarcinoma",
            "Sarcoma",
            "Skin Cutaneous Melanoma",
            "Glioblastoma Multiforme",
            "Ovarian Serous Adenocarcinoma",
        ]

        print(f"使用默认列表，包含 {len(cancer_types)} 种癌症类型")
        return cancer_types

    def get_gene_list(self):
        """获取基因列表（虽然我们主要关注TP53）"""
        import re
        from bs4 import BeautifulSoup

        response = self.session.get(f"{self.base_url}/by-gene", headers=self.headers)
        soup = BeautifulSoup(response.text, "html.parser")

        # 查找基因选择框
        gene_select = soup.find("select", {"id": "gene_symbol_select"})
        genes = []

        if gene_select:
            options = gene_select.find_all("option")
            for option in options[1:]:  # 跳过第一个空选项
                genes.append(option.text.strip())

        return genes

    def download_cancer_data_via_api(self, cancer_type, gene="TP53"):
        """通过API下载指定癌症类型的数据"""
        # 构造API请求URL
        api_url = f"{self.base_url}/data_download"

        params = {"query_gene": gene, "cancer_type": cancer_type}

        try:
            print(f"正在通过API下载 {cancer_type} - {gene} 的数据...")

            response = self.session.get(
                api_url, params=params, headers=self.headers, timeout=30
            )

            if response.status_code == 200:
                # 检查响应内容类型
                content_type = response.headers.get("content-type", "")

                if "json" in content_type:
                    return response.json()
                elif "text/csv" in content_type or "text/plain" in content_type:
                    return response.text
                else:
                    # 尝试解析为文本
                    return response.text
            else:
                print(f"API请求失败: {response.status_code}")
                print(f"响应内容: {response.text[:500]}")
                return None

        except Exception as e:
            print(f"下载 {cancer_type} 时出错: {e}")
            return None

    def simulate_browser_download(self, cancer_type, gene="TP53"):
        """模拟浏览器行为进行下载"""
        # 首先访问主页面设置cookies
        self.session.get(f"{self.base_url}/by-gene", headers=self.headers)

        # 然后尝试直接下载
        download_url = f"{self.base_url}/data_download?query_gene={gene}"

        try:
            print(f"模拟浏览器下载 {cancer_type} - {gene}...")

            response = self.session.get(download_url, headers=self.headers, timeout=30)

            if response.status_code == 200:
                return response.text
            else:
                print(f"下载失败: {response.status_code}")
                return None

        except Exception as e:
            print(f"模拟下载时出错: {e}")
            return None

    def parse_table_data(self, html_content):
        """从HTML表格中解析数据"""
        from bs4 import BeautifulSoup
        import pandas as pd

        soup = BeautifulSoup(html_content, "html.parser")
        table = soup.find("table", {"id": "gene_var_table"})

        if table:
            # 提取表头
            headers = []
            thead = table.find("thead")
            if thead:
                header_row = thead.find("tr")
                if header_row:
                    headers = [
                        th.get_text().strip() for th in header_row.find_all("th")
                    ]

            # 提取数据行
            data = []
            tbody = table.find("tbody")
            if tbody:
                rows = tbody.find_all("tr")
                for row in rows:
                    cols = row.find_all("td")
                    data.append([col.get_text().strip() for col in cols])

            return pd.DataFrame(data, columns=headers)
        else:
            print("未找到数据表格")
            return None

    def save_data(self, data, cancer_type, gene="TP53", format="csv"):
        """保存数据到文件"""
        import os

        # 创建保存目录
        os.makedirs("pancancer_data", exist_ok=True)

        filename = (
            f"pancancer_data/{cancer_type.replace(' ', '_')}_{gene}_data.{format}"
        )

        try:
            if format == "csv":
                if isinstance(data, pd.DataFrame):
                    data.to_csv(filename, index=False, encoding="utf-8")
                elif isinstance(data, str):
                    with open(filename, "w", encoding="utf-8") as f:
                        f.write(data)
                else:
                    # 尝试转换为DataFrame
                    df = pd.DataFrame(data)
                    df.to_csv(filename, index=False, encoding="utf-8")
            elif format == "json":
                with open(filename, "w", encoding="utf-8") as f:
                    json.dump(data, f, ensure_ascii=False, indent=2)
            else:
                with open(filename, "w", encoding="utf-8") as f:
                    f.write(str(data))

            print(f"数据已保存到: {filename}")
            return filename

        except Exception as e:
            print(f"保存文件时出错: {e}")
            return None

    def batch_download_all_cancers(self, gene="TP53"):
        """批量下载所有癌症类型的数据"""
        cancer_types = self.get_cancer_types()
        all_results = {}

        print(f"开始下载 {len(cancer_types)} 种癌症类型的 {gene} 数据...")

        for i, cancer_type in enumerate(cancer_types, 1):
            print(f"\n[{i}/{len(cancer_types)}] 处理: {cancer_type}")

            # 尝试通过API下载
            data = self.download_cancer_data_via_api(cancer_type, gene)

            if not data:
                # 如果API失败，尝试模拟浏览器下载
                print("API下载失败，尝试模拟浏览器下载...")
                data = self.simulate_browser_download(cancer_type, gene)

            if data:
                # 保存数据
                saved_file = self.save_data(data, cancer_type, gene, "csv")
                all_results[cancer_type] = {
                    "file": saved_file,
                    "data_size": len(str(data)),
                }

                # 添加延迟，避免请求过于频繁
                time.sleep(1)
            else:
                print(f"跳过 {cancer_type}，所有下载方法都失败")

        # 生成下载报告
        self.generate_report(all_results, gene)

        return all_results

    def generate_report(self, results, gene):
        """生成下载报告"""
        report_file = f"pancancer_data/download_report_{gene}.txt"

        with open(report_file, "w", encoding="utf-8") as f:
            f.write(f"PanCancer数据下载报告 - {gene}\n")
            f.write("=" * 50 + "\n")
            f.write(f"下载时间: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"总癌症类型数: {len(results)}\n")
            f.write(f"成功下载数: {sum(1 for v in results.values() if v['file'])}\n")
            f.write("\n详细信息:\n")

            for cancer_type, info in results.items():
                status = "成功" if info["file"] else "失败"
                f.write(f"- {cancer_type}: {status}\n")
                if info["file"]:
                    f.write(f"  文件: {info['file']}\n")
                    f.write(f"  数据大小: {info['data_size']} 字符\n")

        print(f"\n下载报告已保存到: {report_file}")


# 使用示例
if __name__ == "__main__":
    spider = PanCancerSpider()

    # 测试获取癌症类型列表
    print("获取癌症类型列表...")
    cancer_types = spider.get_cancer_types()
    print("前5个癌症类型:", cancer_types[:5])

    # 测试单个癌症类型下载
    print("\n测试单个癌症类型下载...")
    test_data = spider.download_cancer_data_via_api("Prostate Adenocarcinoma", "TP53")
    if test_data:
        print("测试下载成功!")
        spider.save_data(test_data, "Prostate Adenocarcinoma", "TP53", "csv")
    else:
        print("测试下载失败，尝试模拟下载...")
        test_data = spider.simulate_browser_download("Prostate Adenocarcinoma", "TP53")
        if test_data:
            spider.save_data(test_data, "Prostate Adenocarcinoma", "TP53", "csv")

    # 询问是否批量下载所有癌症类型
    answer = input("\n是否开始批量下载所有癌症类型的数据? (y/n): ")
    if answer.lower() == "y":
        print("开始批量下载...")
        all_results = spider.batch_download_all_cancers("TP53")
        print(
            f"\n批量下载完成! 成功下载 {sum(1 for v in all_results.values() if v['file'])}/{len(all_results)} 种癌症类型"
        )
    else:
        print("程序结束")
