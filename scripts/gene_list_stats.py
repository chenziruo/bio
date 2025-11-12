#!/usr/bin/env python3
'''
用于统计 gene_lists 目录下基因列表的基因数量分布
'''
import os
import glob
from statistics import median
p = os.path.join('enrich_results','gene_lists','*.txt')
files = sorted(glob.glob(p))
counts = {}
for f in files:
    try:
        with open(f, encoding='utf-8') as fh:
            lines = [l.strip() for l in fh if l.strip()]
        counts[os.path.basename(f)] = len(lines)
    except Exception as e:
        counts[os.path.basename(f)] = None
print(f"Found {len(files)} gene list files")
valid_counts = [v for v in counts.values() if isinstance(v,int)]
if valid_counts:
    print(f"Min: {min(valid_counts)}, Max: {max(valid_counts)}, Median: {median(valid_counts)}")
else:
    print('No readable gene lists')
print('\nPer-file counts:')
for k,v in counts.items():
    print(f"{k}\t{v}")
print('\nFiles with <5 genes:')
for k,v in counts.items():
    if isinstance(v,int) and v<5:
        print(f" - {k}: {v}")
