#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
测试癌症类型提取功能
"""

import sys
import os

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from script import PanCancerSpider


def test_cancer_extraction():
    """测试癌症类型提取功能"""
    spider = PanCancerSpider()

    print("1. 运行网站结构调试...")
    print("=" * 50)
    spider.debug_website_structure()

    print("\n\n2. 测试癌症类型提取...")
    print("=" * 50)
    cancer_types = spider.get_cancer_types()

    print(f"\n最终结果: 获取到 {len(cancer_types)} 种癌症类型")
    print("类型列表:")
    for i, cancer_type in enumerate(cancer_types, 1):
        print(f"  {i:2d}. {cancer_type}")


test_cancer_extraction()
