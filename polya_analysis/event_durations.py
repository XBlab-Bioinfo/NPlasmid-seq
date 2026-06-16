#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pysam
import pandas as pd
import numpy as np
import os

def get_average_event_duration_per_read(bam_file):
    """
    从 Dorado --emit-moves 生成的 BAM 文件中提取 move 数组并计算平均事件时长
    """
    results = []

    with pysam.AlignmentFile(bam_file, "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            read_id = read.query_name

            # Dorado --emit-moves 会在 BAM 里保存 moves 信息
            moves = None
            if read.has_tag("mv"):
                moves = read.get_tag("mv")
            elif read.has_tag("MM"):
                moves = read.get_tag("MM")

            if moves is None:
                print(f"{read_id} is missing the move array; skipped / 缺少 move 数组，跳过")
                continue

            # moves 是 0/1 数组
            event_durations = []
            current_duration = 1
            for i in range(1, len(moves)):
                if moves[i] == 0:
                    current_duration += 1
                else:
                    event_durations.append(current_duration)
                    current_duration = 1
            event_durations.append(current_duration)

            if event_durations:
                avg_dur = np.mean(event_durations)
                results.append({"read_id": read_id, "average_event_duration": avg_dur})

    return pd.DataFrame(results)


if __name__ == "__main__":
    bam_file = "output.bam"   # 换成你的 BAM 文件
    if not os.path.exists(bam_file):
        print(f"BAM file not found / 未找到 BAM 文件: {bam_file}")
        exit(1)

    df = get_average_event_duration_per_read(bam_file)
    if not df.empty:
        out_csv = "output_average_event_durations_per_read.csv"
        df.to_csv(out_csv, index=False)
        print(f"Results saved to / 结果已保存到 {out_csv}")
    else:
        print("No valid move data were found / 没有有效的 move 数据。")
