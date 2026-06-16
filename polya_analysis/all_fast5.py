#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
import matplotlib.pyplot as plt
import pod5

# 输入输出目录
pod5_dir = "merged_pod5"
output_dir = "output_files_pod5"

if not os.path.exists(output_dir):
    os.makedirs(output_dir)

# 列出目录中的所有 POD5 文件
pod5_files = [f for f in os.listdir(pod5_dir) if f.endswith('.pod5')]

for file_name in pod5_files:
    file_path = os.path.join(pod5_dir, file_name)
    base_name = os.path.splitext(file_name)[0]

    print(f"Processing {file_path}")

    with pod5.Reader(file_path) as reader:
        for read in reader.reads():
            read_id = str(read.read_id)
            raw_data = read.signal  # numpy array

            # 保存到 Excel
            df = pd.DataFrame(raw_data, columns=["Signal"])
            excel_file = os.path.join(output_dir, f"{base_name}_{read_id}.xlsx")
            df.to_excel(excel_file, index=False)

            # 画图保存
            plt.figure(figsize=(10, 4))
            plt.plot(raw_data)
            plt.xlabel("Time")
            plt.ylabel("Signal")
            plt.title(f"Signal Data for {read_id}")
            plot_file = os.path.join(output_dir, f"{base_name}_{read_id}.png")
            plt.savefig(plot_file)
            plt.close()
