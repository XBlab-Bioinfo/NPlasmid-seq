#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import glob
import os
import re
import shutil
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# If provided, the contamination module runs in sgRNA/20-nt mode.
# If left empty, the common contamination-detection mode is used.
search_seq = ""


def run_script(script_path):
    """Run a Python script from its own directory."""
    print(f"Running script / 正在运行脚本: {script_path}")
    try:
        script_dir = os.path.dirname(script_path)
        subprocess.run([sys.executable, script_path], check=True, cwd=script_dir)
    except subprocess.CalledProcessError as e:
        print(f"Error while running script / 运行脚本出错: {script_path}; {e}")
        sys.exit(1)


def run_command(cmd_list, use_shell=False):
    """Run a command-line command."""
    if isinstance(cmd_list, (list, tuple)):
        cmd_text = " ".join(map(str, cmd_list))
    else:
        cmd_text = str(cmd_list)
    print(f"Running command / 正在运行命令: {cmd_text}")
    try:
        subprocess.run(cmd_list, check=True, shell=use_shell)
    except subprocess.CalledProcessError as e:
        print(f"Command failed / 命令执行出错: {e}")
        sys.exit(1)


def copy_if_exists(src, dst):
    """Copy a file if it exists."""
    if os.path.exists(src):
        shutil.copy(src, dst)
        print(f"Copied / 已复制: {src} -> {dst}")
    else:
        print(f"Warning: output was not generated / 警告：未生成 {src}")


def count_fastq_reads(fq_file):
    """Count reads in a FASTQ file."""
    with open(fq_file, "r") as f:
        for i, _ in enumerate(f):
            pass
        return (i + 1) // 4 if "i" in locals() else 0


def plot_contam_clusters(consen_dir, data_dir, result_dir, threshold=0.005,
                         title_fontsize=25, label_fontsize=25, pct_fontsize=25):
    """Plot contamination-cluster pie charts for each sample."""
    os.makedirs(result_dir, exist_ok=True)
    fastq_files = glob.glob(os.path.join(consen_dir, "*.fastq"))
    if not fastq_files:
        print("[WARNING] No FASTQ file was found in consen/; skipping contamination pie-chart plotting / consen/ 中未找到 FASTQ，跳过污染饼图绘制。")
        return

    sample_pattern = re.compile(r"(P\d{4})")
    sample_groups = {}
    for fq in fastq_files:
        fname = os.path.basename(fq)
        m = sample_pattern.search(fname)
        if not m:
            print(f"[SKIP] {fname} has no sample ID / 未识别到样本编号，跳过。")
            continue
        sample_id = m.group(1)
        sample_groups.setdefault(sample_id, []).append(fq)

    for sample_id, files in sample_groups.items():
        raw_fq = os.path.join(data_dir, f"{sample_id}.fastq")
        if not os.path.exists(raw_fq):
            print(f"[WARNING] Missing {raw_fq}; skipping {sample_id} / 缺少原始样本 FASTQ，跳过。")
            continue

        total_reads = count_fastq_reads(raw_fq)
        if total_reads == 0:
            print(f"[WARNING] {sample_id} total reads = 0; skipped / 总 reads 数为 0，跳过。")
            continue

        contam_labels = []
        contam_sizes = []
        for idx, fq in enumerate(files, start=1):
            cluster_reads = count_fastq_reads(fq)
            proportion = cluster_reads / total_reads
            if proportion >= threshold:
                contam_labels.append(f"Cluster{idx} ({proportion * 100:.2f}%)")
                contam_sizes.append(cluster_reads)
                print(f"[Contam] {sample_id} Cluster{idx}: {proportion * 100:.2f}%")
            else:
                print(f"[Non-contam] {sample_id} Cluster{idx}: {proportion * 100:.2f}% (ignored)")

        plt.figure(figsize=(7, 7))
        if contam_sizes:
            colors = plt.cm.Set3(range(len(contam_sizes)))
            wedges, texts, autotexts = plt.pie(
                contam_sizes,
                labels=contam_labels,
                colors=colors,
                autopct="%.2f%%",
                startangle=90,
                textprops={"fontsize": pct_fontsize}
            )
            plt.title(f"{sample_id} contamination clusters", fontsize=title_fontsize, fontweight="bold")
            for t in texts:
                t.set_fontsize(label_fontsize)
        else:
            plt.pie([1], labels=["No contamination"], colors=["#66c2a5"])
            plt.text(0, 0, f"{sample_id}\nNo contamination",
                     ha="center", va="center",
                     fontsize=title_fontsize, fontweight="bold")
            plt.title(f"{sample_id} contamination clusters", fontsize=title_fontsize, fontweight="bold")

        out_path = os.path.join(result_dir, f"{sample_id}_contam_piechart.png")
        plt.savefig(out_path, dpi=300, bbox_inches="tight")
        plt.close()
        print(f"[OK] Saved {out_path}")


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    word_dir = os.path.join(base_dir, "word")

    if not os.path.isdir(word_dir):
        print("Error: the word/ folder was not found / 错误：找不到 word 文件夹")
        sys.exit(1)

    # Step 1: Generate the plasmid metadata Excel file.
    create_excel = os.path.join(word_dir, "create_metadata_excel.py")
    run_script(create_excel)

    # Step 2: Generate refinfo.yaml and Demuinfo.yaml from Word/Excel metadata.
    generate_yaml = os.path.join(word_dir, "generate_yaml.py")
    run_script(generate_yaml)

    # Step 3: Copy YAML configuration files to the project root directory.
    for yaml_name in ["refinfo.yaml", "Demuinfo.yaml"]:
        src = os.path.join(word_dir, yaml_name)
        dst = os.path.join(base_dir, yaml_name)
        copy_if_exists(src, dst)

    # Step 4: Automatically detect the input FASTQ.GZ file and run demultiplexing.
    fastq_files = glob.glob(os.path.join(base_dir, "*.fastq.gz"))
    if len(fastq_files) == 0:
        print("Error: no .fastq.gz file was found in the project root / 错误：项目根目录下未找到 .fastq.gz 文件")
        sys.exit(1)
    if len(fastq_files) > 1:
        print("Error: multiple .fastq.gz files were found. Please keep only one input FASTQ.GZ file in the project root / 错误：找到多个 .fastq.gz 文件，请确保根目录下只有一个输入文件")
        sys.exit(1)

    fastq_file = os.path.basename(fastq_files[0])
    demultiplex_script = os.path.join(base_dir, "demultiplex_pipeline", "demultiplex_reads.py")
    run_command([
        sys.executable, demultiplex_script,
        "all",
        "-n", fastq_file,
        "-d", "Demuinfo.yaml",
        "-r", "refinfo.yaml"
    ])

    # Step 5: Generate the IGV batch file.
    igv_script = os.path.join(base_dir, "generate_igv_batch.py")
    run_script(igv_script)

    # Step 6: Run IGV batch screenshots if IGV is available.
    igv_batch_file = os.path.join(base_dir, "igv.txt")
    if os.path.exists(igv_batch_file):
        if shutil.which("igv.sh"):
            run_command(["igv.sh", "-b", igv_batch_file])
        else:
            print("Warning: igv.sh was not found in PATH; IGV screenshot generation was skipped / 警告：PATH 中未找到 igv.sh，跳过 IGV 截图生成")
    else:
        print("Warning: igv.txt was not found; skipping IGV execution / 警告：未找到 igv.txt，跳过 IGV 执行")

    # Step 7: Generate consensus sequences with longread_umi.
    consensus_dir = os.path.join(base_dir, "consensus")
    consen_subdir = os.path.join(consensus_dir, "consen")
    racon_outdir = os.path.join(consensus_dir, "racon")
    os.makedirs(consen_subdir, exist_ok=True)
    os.makedirs(racon_outdir, exist_ok=True)

    demux_dir = os.path.join(base_dir, "Demultiplexed")
    fastq_sources = glob.glob(os.path.join(demux_dir, "*random200.fastq"))
    for i, src in enumerate(fastq_sources, start=1):
        orig_name = os.path.basename(src)
        file_name, ext = os.path.splitext(orig_name)
        new_name = f"umi{i}_{file_name}_bins{ext}"
        dst = os.path.join(consen_subdir, new_name)
        shutil.copy(src, dst)
        print(f"Copied and renamed / 已复制并改名: {src} -> {dst}")

    run_command([
        "conda", "run", "-n", "longread_umi",
        "longread_umi", "consensus_racon",
        "-d", consen_subdir,
        "-o", racon_outdir,
        "-r", "3",
        "-t", "16",
        "-p", "map-ont"
    ])

    # Step 8: Generate BLAST-based Word reports.
    blast_script = os.path.join(base_dir, "generate_blast_report.py")
    if os.path.exists(blast_script):
        run_command([sys.executable, blast_script])
    else:
        print("Warning: generate_blast_report.py was not found; skipping BLAST report generation / 警告：未找到 generate_blast_report.py，跳过 BLAST 报告")

    # Step 9: Run contamination detection.
    contam_dir = os.path.join(base_dir, "contamination_detection")
    if search_seq.strip():
        contam20_dir = os.path.join(contam_dir, "20nt")
        contam20_result_dir = os.path.join(contam20_dir, "result")
        os.makedirs(contam20_result_dir, exist_ok=True)
        gridsearch_script = os.path.join(contam20_dir, "gridsearch_3params.py")
        if os.path.exists(gridsearch_script):
            with open(gridsearch_script, "r", encoding="utf-8") as f:
                lines = f.readlines()
            with open(gridsearch_script, "w", encoding="utf-8") as f:
                for line in lines:
                    if line.strip().startswith("search_seq = "):
                        f.write(f'search_seq = "{search_seq}"\n')
                    else:
                        f.write(line)
            print(f"[INFO] Updated search_seq in gridsearch_3params.py to {search_seq} / 已将 gridsearch_3params.py 中的 search_seq 修改为 {search_seq}")
            cur_dir = os.getcwd()
            os.chdir(contam20_dir)
            try:
                run_command([sys.executable, gridsearch_script])
            finally:
                os.chdir(cur_dir)
        else:
            print("Error: gridsearch_3params.py was not found / 错误：未找到 gridsearch_3params.py")
    else:
        contam_data_dir = os.path.join(contam_dir, "data")
        contam_result_dir = os.path.join(contam_dir, "result")
        os.makedirs(contam_data_dir, exist_ok=True)
        os.makedirs(contam_result_dir, exist_ok=True)

        demux_fastqs = glob.glob(os.path.join(base_dir, "Demultiplexed", "*.fastq"))
        sample_pattern = re.compile(r"^P\d{4}\.fastq$")
        for fq in demux_fastqs:
            fname = os.path.basename(fq)
            if sample_pattern.match(fname):
                dst = os.path.join(contam_data_dir, fname)
                shutil.copy(fq, dst)
                print(f"[OK] Copied / 已复制: {fq} -> {dst}")
            else:
                print(f"[SKIP] Skipped / 跳过: {fname}")

        ref_fastas = glob.glob(os.path.join(base_dir, "Reference", "*.fasta"))
        for fa in ref_fastas:
            dst = os.path.join(contam_data_dir, os.path.basename(fa))
            shutil.copy(fa, dst)
            print(f"[OK] Copied / 已复制: {fa} -> {dst}")

        contam_script = os.path.join(contam_dir, "scripts", "run_contamination_detection.py")
        if os.path.exists(contam_script):
            cur_dir = os.getcwd()
            os.chdir(contam_result_dir)
            try:
                run_command([sys.executable, contam_script, "all", "-d", "../data", "-n", "5"])
            finally:
                os.chdir(cur_dir)
        else:
            print("Warning: run_contamination_detection.py was not found; skipping contamination detection / 警告：未找到 run_contamination_detection.py，跳过污染鉴别")

        consen_dir = os.path.join(contam_result_dir, "consen")
        plot_contam_clusters(consen_dir, contam_data_dir, contam_result_dir, threshold=0.005)

    # Step 10: Generate the final HTML report.
    html_report_script = os.path.join(base_dir, "generate_html_report.py")
    if os.path.exists(html_report_script):
        run_command([sys.executable, html_report_script, "--all"])
    else:
        print("Warning: generate_html_report.py was not found; skipping HTML report generation / 警告：未找到 generate_html_report.py，跳过 HTML 报告生成")

    print("Pipeline completed successfully ✅ / 全部流程完成 ✅")


if __name__ == "__main__":
    main()
