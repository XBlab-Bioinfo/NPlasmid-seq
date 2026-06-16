# NPlasmid-seq

NPlasmid-seq is a long-read sequencing workflow for pooled plasmid quality control. It supports plasmid metadata extraction, YAML configuration generation, read demultiplexing based on plasmid-specific end signatures, reference FASTA generation, read-to-reference alignment, consensus-sequence generation, BLAST-based consensus validation, contamination screening, IGV batch-file generation, and HTML/Word report generation.

The workflow is designed for barcode-free pooled plasmid sequencing. Given one pooled long-read FASTQ file and plasmid-specific Word/Excel metadata, NPlasmid-seq assigns reads back to individual plasmids, checks whether reads match the expected plasmid reference, generates per-plasmid consensus/BLAST summaries, and creates an integrated QC report.

<img width="754" height="705" alt="workflow" src="https://github.com/user-attachments/assets/f360c5fd-14a7-4456-a878-4eb55b632170" />

---

## 1. Main features

- Extract plasmid and sgRNA metadata from Word/Excel files.
- Generate `refinfo.yaml` and `Demuinfo.yaml` configuration files automatically.
- Generate plasmid reference FASTA files.
- Demultiplex pooled long reads without barcodes using plasmid-specific end signatures.
- Align demultiplexed reads to the expected plasmid reference.
- Generate IGV batch files and optional IGV screenshots.
- Generate consensus sequences and BLAST-based Word reports.
- Detect potential cross-sample or external contamination.
- Generate an integrated HTML report containing read counts, IGV views, length-distribution plots, BLAST summaries, and contamination assessment.
- Provide bilingual English/Chinese runtime messages to improve accessibility.

---

## 2. Requirements

### 2.1 Python packages

The following Python package versions have been validated:

```bash
pip install python-docx==1.1.2 pandas==2.1.1 openpyxl==3.1.5 numpy==2.1.3 pyyaml
```

If PDF-to-PNG conversion is required for the HTML report, install either `poppler-utils` or ImageMagick separately.

### 2.2 External command-line tools

The full workflow requires the following external tools:

| Tool | Main use |
|---|---|
| `seqkit` | Sequence extraction, FASTQ/FASTA manipulation, and read-length statistics |
| `minimap2` | Long-read alignment to plasmid references |
| `samtools` | BAM/SAM conversion, sorting, and indexing |
| `bwa` | Alignment used by the contamination-detection module |
| `BLAST+` | `makeblastdb` and `blastn` for consensus/reference comparison |
| `longread_umi` | Consensus-sequence generation |
| `IGV` / `igv.sh` | Optional automatic IGV screenshot generation |
| `poppler-utils` or ImageMagick | Optional PDF-to-PNG conversion for HTML rendering |

Example installation with conda/bioconda:

```bash
conda create -n nplasmid-seq python=3.10 -y
conda activate nplasmid-seq

pip install python-docx==1.1.2 pandas==2.1.1 openpyxl==3.1.5 numpy==2.1.3 pyyaml
conda install -c bioconda -c conda-forge seqkit minimap2 samtools bwa blast poppler -y
```

`longread_umi` and IGV should be installed according to their own documentation or your local cluster configuration.

---

## 3. Repository structure

```text
NPlasmid-seq/
├── main.py                                  # Main end-to-end workflow script
├── generate_blast_report.py                 # BLAST result parser and Word report generator
├── generate_html_report.py                  # Final HTML report generator
├── generate_igv_batch.py                    # IGV batch-file generator
├── demultiplex_pipeline/                    # Read demultiplexing and alignment module
│   ├── demultiplex_reads.py
│   ├── read_fastq.py
│   ├── read_input.py
│   └── visualization.py
├── contam_detect/                           # Contamination-detection module
│   └── scripts/
├── polya_analysis/                          # Poly(A)-related auxiliary scripts
├── word/                                    # Plasmid Word/Excel metadata files for a run
│   ├── create_metadata_excel.py
│   ├── generate_yaml.py
│   └── plasmid_sgrna_pre.xlsx
├── test_data/                               # Small test-data metadata and expected-output template
│   ├── word/
│   ├── expected_outputs/
│   └── README_test_data.md
├── workflow.png                             # Workflow diagram
├── refinfo.yaml                             # Example/reference configuration file
└── Demuinfo.yaml                            # Example demultiplexing configuration file
```

Depending on the exact release version, the contamination module may appear as `contam_detect/`. The HTML report generator expects contamination pie charts under:

```text
contam_detect/result/
```

---

## 4. Test data

### 4.1 Public test dataset

The small test dataset used for testing this repository is **NP476**.

Users can download the raw sequencing data by searching the following BioProject ID in NCBI:

```text
PRJNA1347537
```

The corresponding sample is:

```text
PacBio sequencing of pooled plasmids P6-P10
```

The plasmid information required to run the pipeline is already provided under:

```text
test_data/word/
```

This folder contains the plasmid Word documents and the corresponding metadata table:

```text
test_data/word/
├── *.docx
└── plasmid_sgrna_pre.xlsx
```

### 4.2 Recommended test-data layout

After downloading the raw FASTQ file for NP476, organize the test data as follows:

```text
test_data/
├── NP476.fastq.gz                         # Downloaded FASTQ file; can be named differently
├── word/
│   ├── *.docx                             # Plasmid information files for pooled plasmids P6-P10
│   └── plasmid_sgrna_pre.xlsx             # Plasmid/sgRNA metadata table
├── expected_outputs/
│   ├── refinfo.yaml
│   ├── Demuinfo.yaml
│   ├── Demultiplexed/
│   ├── Reference/
│   └── NPlasmid_seq_report.html
└── README_test_data.md
```

The raw FASTQ file is not required to be committed to GitHub. For reproducibility, it is better to provide the BioProject ID and sample description rather than uploading a large FASTQ file directly to the repository.

### 4.3 Downloading the FASTQ from NCBI

One possible workflow is:

```bash
# 1. Search the BioProject ID on NCBI SRA:
#    PRJNA1347537
#
# 2. Identify the SRA run corresponding to:
#    PacBio sequencing of pooled plasmids P6-P10
#
# 3. Download the run with SRA Toolkit, replacing SRRXXXXXXX with the actual run accession:
prefetch SRRXXXXXXX
fasterq-dump SRRXXXXXXX -O test_data/raw

gzip test_data/raw/*.fastq
```

Then copy or rename the downloaded FASTQ file into the project root before running `main.py`:

```bash
cp test_data/raw/*.fastq.gz ./NP476.fastq.gz
```

The main workflow currently expects **one `.fastq.gz` file** in the project root. If multiple `.fastq.gz` files are present, remove or move the unrelated files before running the pipeline.

---

## 5. Input preparation

For a full run from raw reads, prepare the project directory as follows:

```text
NPlasmid-seq/
├── NP476.fastq.gz                         # One pooled long-read FASTQ.GZ file
├── word/
│   ├── *.docx                             # Plasmid Word files
│   └── plasmid_sgrna_pre.xlsx             # Initial plasmid/sgRNA table
└── main.py
```

Important notes:

- Word documents are required when generating `plasmid_sgrna.xlsx` from `plasmid_sgrna_pre.xlsx`.
- The metadata-generation script extracts plasmid IDs, plasmid names, plasmid sequence lengths, and sgRNA strand information from the Word files.
- If a finalized `word/plasmid_sgrna.xlsx` is already provided, the metadata-generation step can be skipped manually.
- Only one input `.fastq.gz` file should be present in the project root when running `main.py`.

---

## 6. Running the full workflow

After installing all dependencies and placing the input `.fastq.gz` file in the project root, run:

```bash
python main.py
```

The main workflow performs the following steps:

1. Generate `word/plasmid_sgrna.xlsx` from Word documents and `plasmid_sgrna_pre.xlsx`.
2. Generate `word/refinfo.yaml` and `word/Demuinfo.yaml`.
3. Copy YAML files to the project root as `refinfo.yaml` and `Demuinfo.yaml`.
4. Demultiplex pooled reads and generate reference/alignment files.
5. Generate the IGV batch file.
6. Run IGV screenshot generation if `igv.sh` is available.
7. Generate consensus sequences with `longread_umi`.
8. Generate BLAST-based Word reports.
9. Run contamination detection and contamination-cluster plotting.
10. Generate the final HTML report.

---

## 7. Running individual modules

### 7.1 Generate metadata and YAML files

```bash
cd word
python create_metadata_excel.py
python generate_yaml.py
cd ..
```

Expected outputs:

```text
word/plasmid_sgrna.xlsx
word/refinfo.yaml
word/Demuinfo.yaml
```

Copy YAML files to the project root if this is not done automatically:

```bash
cp word/refinfo.yaml ./refinfo.yaml
cp word/Demuinfo.yaml ./Demuinfo.yaml
```

### 7.2 Run demultiplexing and reference alignment

```bash
python demultiplex_pipeline/demultiplex_reads.py all \
  -n NP476.fastq.gz \
  -d Demuinfo.yaml \
  -r refinfo.yaml
```

Expected outputs include:

```text
Reference/
Demultiplexed/
Visualization/
```

### 7.3 Generate IGV batch file

```bash
python generate_igv_batch.py
```

Expected output:

```text
igv.txt
```

If IGV is configured correctly, screenshots can be generated using the IGV batch file. The HTML report expects IGV PNG files directly under:

```text
IGV/
```

For example:

```text
IGV/P2202.sorted_by_strand.png
```

### 7.4 Generate BLAST Word reports

```bash
python generate_blast_report.py
```

Expected output directory:

```text
BLAST/doc_blast_result/
```

For example:

```text
BLAST/doc_blast_result/P2202.docx
```

### 7.5 Run contamination detection

```bash
python contam_detect/scripts/run_contamination_detection.py all -d contam_detect/data -n 5
```

Expected output directory:

```text
contam_detect/result/
```

The HTML report expects contamination pie charts under:

```text
contam_detect/result/{sample}_contam_piechart.png
```

### 7.6 Generate the final HTML report

For all detected samples:

```bash
python generate_html_report.py --all
```

For selected samples:

```bash
python generate_html_report.py --samples P2202,P2280
```

Default output:

```text
NPlasmid_seq_report.html
```

---

## 8. Expected output directories

After a complete run, the following files and folders are expected:

```text
NPlasmid-seq/
├── word/
│   ├── plasmid_sgrna.xlsx
│   ├── refinfo.yaml
│   └── Demuinfo.yaml
├── refinfo.yaml
├── Demuinfo.yaml
├── Reference/
│   └── *.fasta
├── Demultiplexed/
│   ├── *.fastq
│   ├── *.pdf
│   └── Demultiplex_stats.txt
├── Visualization/
│   ├── *.bam
│   └── *.bai
├── IGV/
│   └── *.sorted_by_strand.png
├── consensus/
│   └── racon/
│       └── consensus_racon.fa
├── BLAST/
│   └── doc_blast_result/
│       └── *.docx
├── contam_detect/
│   └── result/
│       └── *_contam_piechart.png
└── NPlasmid_seq_report.html
```

---


## 9. Notes on large files and GitHub

Raw sequencing files and generated results can be large. We recommend **not** committing the following files/directories directly to GitHub:

```text
*.fastq
*.fastq.gz
*.fq
*.fq.gz
*.bam
*.bai
*.sam
Demultiplexed/
Visualization/
IGV/
BLAST/
consensus/
contam_detect/result/
```

Instead, provide:

- the public BioProject ID for raw data access;
- small metadata files under `test_data/word/`;
- small expected-output examples if needed;
- links to GitHub Releases, Zenodo, Figshare, or NCBI for large files.

Recommended `.gitignore` entries:

```gitignore
# Raw long-read sequencing files
*.fastq
*.fastq.gz
*.fq
*.fq.gz

# Alignment files
*.sam
*.bam
*.bai

# Generated workflow outputs
Reference/
Demultiplexed/
Visualization/
IGV/
BLAST/
consensus/
contam_detect/result/

# Python cache
__pycache__/
*.pyc
```

If you want to include small example outputs in `test_data/expected_outputs/`, add exceptions to `.gitignore` as needed.

---

## 10. Runtime messages

Runtime messages are written in bilingual English/Chinese format to facilitate broader adoption while keeping the workflow accessible to Chinese users.

Example:

```text
[OK] Generated ./doc_blast_result/P2202.docx / 已生成 ./doc_blast_result/P2202.docx
```

---

## 11. Citation and data availability

If you use the public NP476 test dataset, cite or report the following information:

```text
BioProject ID: PRJNA1347537
Sample: PacBio sequencing of pooled plasmids P6-P10
```

The plasmid metadata required for running the test dataset is provided in:

```text
test_data/word/
```
