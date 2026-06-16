#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
根据分流后的 FASTQ 中的 read IDs，从 single_fast5 目录中筛选对应的 fast5。
支持：
- FASTQ 头含 '_R' 后缀（会自动去掉）；
- 去掉 runid 等空格后的附加信息；
- 去掉常见前后缀（read_/output_）；
- .fastq 或 .fastq.gz。
"""

import os
import sys
import shutil
import re
import gzip
from Bio import SeqIO
import h5py

UUID_RE = re.compile(r'[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}')

def normalize_read_id(s: str) -> str:
    """
    将各种形式的 read 名规范化为：小写的 36 位 UUID（带连字符）。
    规则：
      - 只取第一段（空格前），去掉前导 '@'
      - 去掉尾部 '_R'
      - 去掉前缀 'read_' / 'output_'
      - 用正则提取首个 UUID；找不到则返回清洗后的 token（小写）
    """
    token = s.strip().split()[0]
    if token.startswith('@'):
        token = token[1:]
    if token.endswith('_R'):
        token = token[:-2]
    for prefix in ('read_', 'output_'):
        if token.startswith(prefix):
            token = token[len(prefix):]
    m = UUID_RE.search(token)
    return (m.group(0).lower() if m else token.lower())

def extract_read_ids(fastq_file):
    """从 fastq(.gz) 文件中提取所有（规范化后的）read ID"""
    ids = set()
    opener = gzip.open if fastq_file.endswith('.gz') else open
    with opener(fastq_file, 'rt') as fh:
        for record in SeqIO.parse(fh, "fastq"):
            ids.add(normalize_read_id(record.id))
    return ids

def get_fast5_read_id(fast5_path):
    """从单个 fast5 文件中提取 read_id（规范化后返回）"""
    try:
        with h5py.File(fast5_path, "r") as f:
            if "Raw/Reads" not in f:
                return None
            for rg in f["Raw/Reads"].keys():
                rid = f["Raw/Reads"][rg].attrs.get("read_id")
                if rid is None:
                    continue
                rid = rid.decode() if isinstance(rid, (bytes, bytearray)) else str(rid)
                return normalize_read_id(rid)
    except Exception as e:
        print(f"⚠️ Error while reading {fast5_path} / 读取 {fast5_path} 出错: {e}")
    return None

def filter_fast5(single_fast5_dir, read_ids, output_dir):
    """根据 read IDs 从 single_fast5 目录筛选 fast5 文件"""
    os.makedirs(output_dir, exist_ok=True)

    total, kept = 0, 0
    missed_examples = []
    for root, _, files in os.walk(single_fast5_dir):
        for file in files:
            if not file.endswith(".fast5"):
                continue
            total += 1
            path = os.path.join(root, file)
            rid = get_fast5_read_id(path)
            if rid and rid in read_ids:
                shutil.copy2(path, os.path.join(output_dir, file))
                kept += 1
            else:
                if len(missed_examples) < 5:
                    missed_examples.append((file, rid))

    print(f"Scanned {total} fast5 files and retained {kept} matched reads / 总共扫描 {total} 个 fast5，保留 {kept} 个匹配的 read。")
    if kept == 0 and total > 0:
        print("⚠️ No fast5 files were matched. Please check whether the FASTQ read names contain complete UUIDs / 未匹配到任何 fast5。请检查 FASTQ 的 read 名是否包含完整 UUID。")
    if missed_examples:
        print("Examples of unmatched entries; normalized fast5 read_id values are shown below / 未命中的示例，规范化后的 fast5 read_id 如下：")
        for fname, rid in missed_examples:
            print(f"  - {fname} -> {rid}")

def main():
    if len(sys.argv) != 4:
        print("Usage: python select_fastq.py demultiplexed.fastq(.gz) single_fast5_dir output_dir / 用法: python select_fastq.py 分流后的.fastq(.gz) single_fast5目录 输出目录")
        sys.exit(1)

    fastq_file = sys.argv[1]
    single_fast5_dir = sys.argv[2]
    output_dir = sys.argv[3]

    read_ids = extract_read_ids(fastq_file)
    print(f"Extracted {len(read_ids)} normalized read IDs from {fastq_file} / 从 {fastq_file} 提取到 {len(read_ids)} 个（规范化的）read IDs")
    filter_fast5(single_fast5_dir, read_ids, output_dir)

if __name__ == "__main__":
    main()
