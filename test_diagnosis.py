'''
测试和诊断PanCancer网站访问及数据提取问题
'''
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import requests
from bs4 import BeautifulSoup
import re
import json


def test_website_analysis():
    """测试网站分析功能"""

    base_url = "http://lit-evi.hzau.edu.cn/PanCancer"
    headers = {
        "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/91.0.4472.124 Safari/537.36",
        "Accept": "application/json, text/plain, */*",
        "Accept-Language": "zh-CN,zh;q=0.9,en;q=0.8",
        "X-Requested-With": "XMLHttpRequest",
        "Referer": "http://lit-evi.hzau.edu.cn/PanCancer/by-gene",
    }

    session = requests.Session()

    try:
        print("=== 访问网站主页 ===")
        response = session.get(f"{base_url}/by-gene", headers=headers, timeout=10)
        print(f"响应状态码: {response.status_code}")
        print(f"响应头Content-Type: {response.headers.get('content-type', '未知')}")

        if response.status_code != 200:
            print("网站访问失败!")
            return

        soup = BeautifulSoup(response.text, "html.parser")

        print("\n=== 查找选择框 ===")
        selects = soup.find_all("select")
        print(f"找到 {len(selects)} 个选择框:")

        cancer_types_found = []

        for i, select in enumerate(selects):
            select_id = select.get("id", "无ID")
            select_name = select.get("name", "无name")
            print(f"  选择框 {i+1}: ID='{select_id}', Name='{select_name}'")

            options = select.find_all("option")
            print(f"    选项数量: {len(options)}")

            # 检查是否包含癌症类型
            for option in options:
                value = option.get("value", "")
                text = option.get_text().strip()
                if any(
                    keyword in text.lower()
                    for keyword in [
                        "cancer",
                        "carcinoma",
                        "adenocarcinoma",
                        "lymphoma",
                        "leukemia",
                        "sarcoma",
                    ]
                ):
                    cancer_types_found.append(text)
                    print(f"      癌症类型: '{text}' (value='{value}')")

        print(f"\n从选择框找到 {len(cancer_types_found)} 个癌症类型")

        print("\n=== 分析JavaScript代码 ===")
        scripts = soup.find_all("script")
        print(f"找到 {len(scripts)} 个script标签")

        cancer_list_found = []

        for i, script in enumerate(scripts):
            if script.string:
                content = script.string

                # 查找cancer相关的数组或变量
                if "cancer" in content.lower():
                    print(f"  脚本 {i+1} 包含cancer关键词")

                    # 查找数组模式
                    array_patterns = [
                        r"cancer[_\s]*types?\s*[:=]\s*\[(.*?)\]",
                        r"cancerTypes\s*[:=]\s*\[(.*?)\]",
                        r"cancer_list\s*[:=]\s*\[(.*?)\]",
                        r"\[([^]]*(?:cancer|carcinoma|adenocarcinoma)[^]]*)\]",
                    ]

                    for pattern in array_patterns:
                        matches = re.findall(
                            pattern, content, re.IGNORECASE | re.DOTALL
                        )
                        for match in matches:
                            # 提取数组中的字符串
                            items = re.findall(
                                r'"([^"]*(?:cancer|carcinoma|adenocarcinoma|lymphoma|leukemia|sarcoma)[^"]*)"',
                                match,
                                re.IGNORECASE,
                            )
                            cancer_list_found.extend(items)

                            if items:
                                print(f"    找到癌症类型数组: {items[:3]}...")

        print(f"\n从JavaScript找到 {len(cancer_list_found)} 个癌症类型")

        print("\n=== 测试API端点 ===")

        # 测试1: 直接访问data_download
        api_url = f"{base_url}/data_download"
        print(f"测试API: {api_url}")

        try:
            # 不带参数
            response = session.get(api_url, headers=headers, timeout=10)
            print(f"  无参数请求: 状态码={response.status_code}")
            print(f"  响应长度: {len(response.text)}")
            if response.text:
                print(f"  响应前100字符: {response.text[:100]}")
        except Exception as e:
            print(f"  无参数请求失败: {e}")

        # 测试2: 带基本参数
        test_params = {
            "query_gene": "TP53",
            "cancer_type": "Head and Neck Squamous Cell Carcinoma",
        }

        try:
            response = session.get(
                api_url, params=test_params, headers=headers, timeout=10
            )
            print(f"  带参数请求: 状态码={response.status_code}")
            print(f"  响应长度: {len(response.text)}")
            if response.text:
                print(f"  响应前100字符: {response.text[:100]}")
        except Exception as e:
            print(f"  带参数请求失败: {e}")

        # 测试3: 尝试不同的参数名
        alternative_params = [
            {"gene": "TP53", "cancer": "Head and Neck Squamous Cell Carcinoma"},
            {
                "gene_symbol": "TP53",
                "cancer_type": "Head and Neck Squamous Cell Carcinoma",
            },
            {"query_gene": "TP53"},
        ]

        for params in alternative_params:
            try:
                response = session.get(
                    api_url, params=params, headers=headers, timeout=10
                )
                print(
                    f"  参数 {params}: 状态码={response.status_code}, 长度={len(response.text)}"
                )
                if len(response.text) > 100:  # 如果有内容
                    print(f"    响应前100字符: {response.text[:100]}")
            except Exception as e:
                print(f"  参数 {params} 请求失败: {e}")

        print("\n=== 查找表单和隐藏输入 ===")
        forms = soup.find_all("form")
        print(f"找到 {len(forms)} 个表单")

        for i, form in enumerate(forms):
            form_action = form.get("action", "")
            form_method = form.get("method", "GET")
            print(f"  表单 {i+1}: action='{form_action}', method='{form_method}'")

            inputs = form.find_all("input")
            for inp in inputs:
                inp_name = inp.get("name", "")
                inp_type = inp.get("type", "")
                inp_value = inp.get("value", "")
                print(
                    f"    输入: name='{inp_name}', type='{inp_type}', value='{inp_value}'"
                )

        # 查找所有输入元素
        all_inputs = soup.find_all(["input", "select", "textarea"])
        print(f"\n找到 {len(all_inputs)} 个输入元素")

        return {
            "cancer_types_from_selects": cancer_types_found,
            "cancer_types_from_js": cancer_list_found,
            "total_selects": len(selects),
            "total_scripts": len(scripts),
            "website_accessible": True,
        }

    except Exception as e:
        print(f"分析网站时出错: {e}")
        return {"website_accessible": False, "error": str(e)}


if __name__ == "__main__":
    print("开始诊断网站问题...")
    result = test_website_analysis()

    print(f"\n=== 诊断结果 ===")
    print(f"网站可访问: {result.get('website_accessible', False)}")
    if result.get("website_accessible"):
        print(
            f"找到的癌症类型总数: {len(result.get('cancer_types_from_selects', [])) + len(result.get('cancer_types_from_js', []))}"
        )

        all_cancer_types = result.get("cancer_types_from_selects", []) + result.get(
            "cancer_types_from_js", []
        )
        unique_cancer_types = list(set(all_cancer_types))

        print(f"去重后癌症类型数: {len(unique_cancer_types)}")

        if unique_cancer_types:
            print("找到的癌症类型:")
            for i, ct in enumerate(unique_cancer_types[:10], 1):
                print(f"  {i}. {ct}")
            if len(unique_cancer_types) > 10:
                print(f"  ... 还有 {len(unique_cancer_types)-10} 个")
    else:
        print(f"错误信息: {result.get('error', '未知错误')}")
