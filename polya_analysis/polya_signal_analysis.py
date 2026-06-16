import os
import glob
import pandas as pd
from Bio import SeqIO
import numpy as np
import time
import re
from openpyxl.utils import get_column_letter
import argparse
import gzip
import pysam

# 设置命令行参数
def parse_args():
    parser = argparse.ArgumentParser(description="处理测序数据和分析结果")
    parser.add_argument('-r', '--reference', required=True, help="参考序列文件（.fasta）")
    parser.add_argument('-q', '--fastq', required=True, help="测序文件（.fastq/.fastq.gz）")
    parser.add_argument('-e', '--excel-folder', required=True, help="包含Excel文件的文件夹路径")
    parser.add_argument('-o', '--output-excel', required=True, help="输出的Excel文件路径")
    parser.add_argument('-d', '--avg-duration', required=True, help="（保留但不再使用）事件时长CSV文件路径")
    return parser.parse_args()

def fuzzy_match(seq1, seq2, max_edits):
    matches = find_approximate_matches(seq1, seq2, max_edits)
    best_match = None
    for start, distance in matches:
        end = start + len(seq1)
        if best_match is None or distance < best_match[2]:
            best_match = (start, end, distance)
    return (best_match[0], best_match[1]) if best_match else (None, None)

def find_approximate_matches(seq1, seq2, max_edits):
    matches = []
    len1, len2 = len(seq1), len(seq2)
    for i in range(len2 - len1 + 1):
        subseq = seq2[i:i + len1]
        distance = sum(1 for a, b in zip(seq1, subseq) if a != b)
        if distance <= max_edits:
            matches.append((i, distance))
    return matches

def find_polyA_positions(sequence, max_edits=6):
    polyA_positions = []
    prefix = "TTGAATAAAGCCTGAGTAGG"  # PolyA前面20bp的前缀
    suffix = "GAAAACGAAGAGCCAGGTGG"  # PolyA后面20bp的后缀

    # 正向查找前缀和后缀位置
    forward_positions = find_approximate_matches(prefix, sequence, max_edits)
    reverse_positions = find_approximate_matches(suffix, sequence, max_edits)

    # 前缀与后缀间距限制（≤100bp）
    for start_prefix, _ in forward_positions:
        for start_suffix, _ in reverse_positions:
            if 0 < start_suffix - (start_prefix + len(prefix)) <= 100:
                polyA_positions.append(start_prefix)
                break

    # 兜底：寻找 ≥10 个连续 A 的片段作为候选
    for match in re.finditer(r'A{10,}', sequence):
        polyA_start = match.start()
        close_to_existing = any(abs(polyA_start - pos) <= 100 for pos in polyA_positions)
        if not close_to_existing:
            polyA_positions.append(polyA_start)

    return sorted(set(polyA_positions))

def refine_boundaries(signals, start_index, end_index, window_size=15, step_size=8, change_threshold=100):
    refined_start, refined_end = start_index, end_index
    # 从左到右细化起点
    for i in range(start_index, min(start_index + 100, len(signals)-window_size), step_size):
        window = signals[i:i + window_size]
        variance = np.var(window)
        if i == start_index:
            prev_variance = variance
            continue
        variance_diff = abs(variance - prev_variance)
        if variance_diff < change_threshold:
            refined_start = i
            break
        prev_variance = variance

    # 从右到左细化终点
    left_bound = max(0, end_index - 100)
    for i in range(left_bound, max(left_bound, end_index - window_size), step_size):
        window = signals[i:i + window_size]
        variance = np.var(window)
        if i == left_bound:
            prev_variance = variance
            continue
        variance_diff = abs(variance - prev_variance)
        if variance_diff > change_threshold:
            refined_end = i + window_size
            break
        prev_variance = variance

    return refined_start, refined_end

def process_excel_for_signal(file_path, polyA_positions, fastq_length):
    """
    关键修改：ratio = 电信号点数 / FASTQ碱基长度
    用 signal_position = int(polyA_start_fastq * ratio) 作为信号起点估计。
    """
    df = pd.read_excel(file_path)
    signal_length = len(df)  # 电信号点数（行数）
    results = []

    # 若该 read 的 Excel 文件名以 _R.xlsx 结尾，则将信号倒序（与反向互补的序列方向一致）
    if file_path.endswith('_R.xlsx'):
        df = df[::-1].reset_index(drop=True)

    # 新 ratio：电信号点数 / FASTQ 碱基长度
    if fastq_length <= 0:
        print(f"Warning: FASTQ length <= 0 for {file_path}, skip.")
        return []
    ratio = signal_length / float(fastq_length)

    print(f"Processing file: {file_path}")
    print(f"Signal length: {signal_length}, FASTQ length: {fastq_length}, Ratio (signals/bases): {ratio:.6f}")

    for polyA_position in polyA_positions:
        signal_position = int(polyA_position * ratio)
        start = max(0, signal_position - 1000)
        end = min(signal_length, signal_position + 2000)

        if 'Signal' not in df.columns:
            print(f"Warning: 'Signal' column not found in {file_path}.")
            continue

        signals = df['Signal'][start:end].values
        print(f"PolyA start (FASTQ): {polyA_position}, estimated signal pos: {signal_position}, window: [{start}, {end})")

        if len(signals) == 0:
            print("Warning: No signals found in the given range.")
            continue

        window_size = 50
        step_size = 20

        variances = []
        for i in range(0, len(signals) - window_size + 1, step_size):
            window = signals[i:i + window_size]
            variance = np.var(window)
            variances.append((i, variance))

        variance_values = [v for _, v in variances]
        variance_changes = [abs(j - i) for i, j in zip(variance_values[:-1], variance_values[1:])]

        change_threshold = 1000
        trend_range = 10

        longest_polyA_start = None
        longest_polyA_end = None
        longest_polyA_length = 0
        current_start = None
        current_length = 0

        for i in range(len(variance_changes) - trend_range + 1):
            window_changes = variance_changes[i:i + trend_range]
            low_variance_count = sum(change < change_threshold for change in window_changes)

            if low_variance_count > trend_range // 2:
                if current_start is None:
                    current_start = variances[i][0]
                current_length += step_size
            else:
                if current_start is not None:
                    if current_length > longest_polyA_length:
                        longest_polyA_start = current_start
                        longest_polyA_end = variances[i + trend_range - 1][0]
                        longest_polyA_length = current_length
                    current_start = None
                    current_length = 0

        if current_start is not None and current_length > longest_polyA_length:
            longest_polyA_start = current_start
            longest_polyA_end = variances[-1][0]
            longest_polyA_length = current_length

        if longest_polyA_start is not None and longest_polyA_end is not None:
            refined_start, refined_end = refine_boundaries(signals, longest_polyA_start, longest_polyA_end)
            # 将信号区间长度换算回碱基长度
            polyA_length_var = (refined_end - refined_start) / ratio

            results.append((
                int(refined_start + start),
                int(refined_end + start),
                int(polyA_position),
                int(polyA_length_var)
            ))
            print(f"Refined PolyA start: {refined_start+start}, end: {refined_end+start}, length(bases): {polyA_length_var:.2f}")
        else:
            print("Warning: PolyA start or end variance could not be determined.")

    return results

# ===== 新增：更稳健地定位 Excel 文件 =====
def _norm_read_id(x: str) -> str:
    """规范化 read_id：去掉前后空格，仅保留第一段（防 runid 等），去掉前缀/后缀。"""
    x = x.strip().split()[0]
    x = re.sub(r'^(output_|read_)', '', x, flags=re.IGNORECASE)
    x = re.sub(r'\.xlsx$', '', x, flags=re.IGNORECASE)
    return x

def resolve_excel_path(excel_folder: str, read_id: str):
    """
    更健壮的 Excel 定位：
    1) 直接尝试 output_{read_id}.xlsx
    2) 如果 read_id 以 _R 结尾，尝试去掉 _R；如果不以 _R 结尾，也尝试加上 _R
    3) 递归在 excel_folder 内用 glob 筛选 *{core_id}*.xlsx，优先匹配 output_/read_ 前缀
    返回绝对路径；找不到则返回 None。
    """
    core = _norm_read_id(read_id)
    candidates = [
        os.path.join(excel_folder, f"output_{core}.xlsx"),
        os.path.join(excel_folder, f"output_{core}_R.xlsx"),
        os.path.join(excel_folder, f"read_{core}.xlsx"),
        os.path.join(excel_folder, f"read_{core}_R.xlsx"),
    ]

    # 如果 read_id 带 _R，再试去掉；如果不带，再试加上
    if core.endswith("_R"):
        core2 = core[:-2]
        candidates += [
            os.path.join(excel_folder, f"output_{core2}.xlsx"),
            os.path.join(excel_folder, f"read_{core2}.xlsx"),
        ]
    else:
        core2 = core + "_R"
        candidates += [
            os.path.join(excel_folder, f"output_{core2}.xlsx"),
            os.path.join(excel_folder, f"read_{core2}.xlsx"),
        ]

    # 先按上述候选表逐个直接命中
    for p in candidates:
        if os.path.exists(p):
            return os.path.abspath(p)

    # 再做一次递归搜索（适配子目录/大小写/额外前缀）
    patt = os.path.join(excel_folder, "**", f"*{core}*.xlsx")
    hits = glob.glob(patt, recursive=True)

    if hits:
        # 优先包含 output_ 或 read_ 的命名；其次选最短路径
        def score(path):
            name = os.path.basename(path).lower()
            s = 0
            if name.startswith("output_") or name.startswith("read_"):
                s -= 10
            if name.endswith("_r.xlsx"):
                # 如果原 read_id 也带 _R，就更优；否则略降权
                s -= 2 if core.endswith("_r") else 0
            # 次要：路径越短越优
            s += len(path)
            return s
        hits.sort(key=score)
        return os.path.abspath(hits[0])

    return None
# ===== 新增部分结束 =====

import gzip, pysam, io

def process_fastq_and_excels(fastq_file, excel_folder, output_excel, avg_duration_file):
    start_time = time.time()
    results = {}

    # 说明：采用 signals/bases 的比例法，avg_duration_file 将被忽略
    if avg_duration_file:
        print(f"Notice: the 'signals/FASTQ_length' estimation method is used, so -d/--avg-duration ({avg_duration_file}) will be ignored / 已采用 'signals/FASTQ_length' 估算法，参数 -d/--avg-duration ({avg_duration_file}) 将被忽略。")

    # 遍历 FASTQ（支持 .gz）
    with pysam.FastxFile(fastq_file) as fh:
        for record in fh:
            read_id = record.name      # 裸 UUID 或包含 _R 的 ID
            sequence = record.sequence
            fastq_len = len(sequence)

            polyA_positions = find_polyA_positions(sequence)
            print(f"Read ID: {read_id}, PolyA Positions: {polyA_positions}")

            if not polyA_positions:
                print(f"No polyA position was found for read / 未找到polyA位置：{read_id}")
                continue

            # ===== 使用更稳健的 Excel 定位 =====
            excel_file_path = resolve_excel_path(excel_folder, read_id)
            if not excel_file_path:
                print("Corresponding Excel file not found / 对应的Excel文件未找到：",
                      f"read_id={read_id}",
                      f"excel_folder(abs)={os.path.abspath(excel_folder)}",
                      sep="\n  ")
                # 可选：列出目录里前几十个 .xlsx 做人工核对
                try:
                    sample_list = [f for f in os.listdir(excel_folder) if f.lower().endswith(".xlsx")]
                    print("  Example .xlsx files in the directory / 目录中部分 .xlsx：", sample_list[:10])
                except Exception as e:
                    print("  Failed to list the directory / 无法列目录：", e)
                continue
            else:
                print("Excel file located / 已定位 Excel：", excel_file_path)
            # ===== 定位结束 =====

            # 调用 Excel 处理（使用新 ratio 方案）
            polya_results = process_excel_for_signal(
                excel_file_path, polyA_positions, fastq_len
            )

            if not polya_results:
                continue

            if read_id not in results:
                results[read_id] = {"Read ID": read_id}

            for idx, (polyA_start_signal, polyA_end_signal, polyA_start_fastq, polyA_length_var) in enumerate(polya_results):
                results[read_id][f"PolyA{idx + 1}_start_signal"] = polyA_start_signal
                results[read_id][f"PolyA{idx + 1}_end_signal"] = polyA_end_signal
                results[read_id][f"PolyA{idx + 1}_start_fastq"] = polyA_start_fastq
                results[read_id][f"PolyA{idx + 1}_len"] = polyA_length_var

    # 输出结果到 Excel
    if results:
        results_df = pd.DataFrame.from_dict(results, orient='index')
        results_df.to_excel(output_excel, index=False)

        # 自动调整列宽
        from openpyxl import load_workbook
        wb = load_workbook(output_excel)
        ws = wb.active
        for column in ws.columns:
            max_length = 0
            col_letter = get_column_letter(column[0].column)
            for cell in column:
                try:
                    max_length = max(max_length, len(str(cell.value)))
                except Exception:
                    pass
            ws.column_dimensions[col_letter].width = max_length + 2
        wb.save(output_excel)

    end_time = time.time()
    print(f"Total execution time: {end_time - start_time:.2f} seconds")

# 示例调用
args = parse_args()
fastq_file = args.fastq
excel_folder = args.excel_folder
output_excel = args.output_excel
avg_duration_file = args.avg_duration

process_fastq_and_excels(fastq_file, excel_folder, output_excel, avg_duration_file)
