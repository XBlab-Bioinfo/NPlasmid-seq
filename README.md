# NPlasmid-seq

Barcode-free quality control of pooled plasmids from long reads.

Cas9-RNP linearises each plasmid at a programmed backbone coordinate. The pair
of sequences created at the two ends of the resulting linear molecule is unique
to that cut site, so the cut site itself is the sample address: no barcodes, no
separate indexing PCR, no per-sample library. NPlasmid-seq assigns pooled reads
back to individual plasmids from those terminal signatures, classifies the
assigned reads against class-diagnostic reference regions, and reports what it
found together with the evidence for every call.

```bash
pip install nplasmid-seq[plot]

nplasmid demux \
  --fastq pool.fastq.gz \
  --manifest samples.tsv \
  --outdir  runs/2026-10-28/demux
```

---

## Contents

1. [Install](#1-install)
2. [Quick start](#2-quick-start)
3. [The sample manifest](#3-the-sample-manifest)
4. [Commands](#4-commands)
5. [What a run produces](#5-what-a-run-produces)
6. [The output contract and the release gate](#6-the-output-contract-and-the-release-gate)
7. [How calls are made](#7-how-calls-are-made)
8. [Counting rules](#8-counting-rules)
9. [Reproducibility](#9-reproducibility)
10. [Test data](#10-test-data)
11. [Upgrading from v1](#11-upgrading-from-v1)
12. [Citing](#12-citing)
13. [中文快速上手](#13-中文快速上手)

---

## 1. Install

Python 3.10 or newer.

```bash
# core: demux, classify, release-check
pip install nplasmid-seq

# plus figures and the HTML report
pip install "nplasmid-seq[plot]"

# everything, including the legacy Word/Excel metadata readers and the tests
pip install "nplasmid-seq[all]"
```

From a clone:

```bash
git clone https://github.com/XBlab-Bioinfo/NPlasmid-seq.git
cd NPlasmid-seq
pip install -e ".[all]"
nplasmid selftest          # ~30 unit and end-to-end tests, no external tools needed
```

### External tools

Only one is required, and only for `nplasmid classify`:

| Tool | Needed for | Required? |
|---|---|---|
| [minimap2](https://github.com/lh3/minimap2) ≥ 2.24 | aligning reads to class-diagnostic regions | for `classify` without `--paf` |

`nplasmid demux`, `nplasmid release-check` and the figure code are pure Python
and need nothing else. If minimap2 is unavailable, align elsewhere and pass the
PAF with `nplasmid classify --paf`.

```bash
conda install -c bioconda minimap2
```

> Dependency versions are deliberately expressed as ranges rather than exact
> pins. The v1 install instructions pinned `pandas==2.1.1` alongside
> `numpy==2.1.3`, a combination that cannot be built (pandas gained NumPy 2
> support in 2.2.2), and `demultiplex_pipeline/requirements.txt` listed conda
> packages in pip syntax, so `pip install -r` failed on its second line. Both
> documented installation routes were broken. Neither listed `matplotlib`,
> which `main.py` imported at line 11, so the entry point could not start even
> when the install succeeded.

---

## 2. Quick start

```bash
# 1. address reads to samples by their terminal signatures
nplasmid demux \
  --fastq      pool.fastq.gz \
  --manifest   samples.tsv \
  --outdir     runs/demo/demux \
  --min-q      10 \
  --terminal-scan 50

# 2. classify one sample's reads against diagnostic regions
nplasmid classify \
  --fastq      runs/demo/demux/per_sample/P2045.fastq.gz \
  --regions    reference/P6_P7_specific_regions.fa \
  --sample-uid P2045 \
  --outdir     runs/demo/classify/P2045

# 3. refuse to call it a release if anything is missing
nplasmid release-check runs/demo --mode manuscript
```

Every command takes an explicit `--outdir`. Nothing is written next to the
source, and running the same command twice with different `--outdir` values
gives two independent runs.

---

## 3. The sample manifest

Sample identity comes from a file you write, not from a pattern matched against
file names.

`samples.tsv`:

```tsv
sample_id	left_signature	right_signature	reference_id	pool
P121	ACGTTGCAACGTTGCAACGTTGCAACGTTGCA	GGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAA	pUC19_P121	NP163
P2045	TTACGGCATTACGGCATTACGGCATTACGGCA	CCGGTTAACCGGTTAACCGGTTAACCGGTTAA	pUC19_P2045	NP163
S1361	GATCGATCGATCGATCGATCGATCGATCGATC	TTCCAAGGTTCCAAGGTTCCAAGGTTCCAAGG	pAAV_S1361	NP163
```

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | Any string. Used verbatim for output file names. |
| `left_signature` | one of the two | Terminal sequence at the 5′ end of the linearised plasmid. |
| `right_signature` | one of the two | Terminal sequence at the 3′ end. |
| `reference_id` | no | Expected reference for downstream alignment. |
| `left_scan_window`, `right_scan_window` | no | How far into each end to search. Defaults to that sample's own signature length. |
| `expected_class` | no | Expected classification result, for QC. |
| *anything else* | no | Kept as sample attributes and carried into the outputs. |

CSV and YAML are accepted too. Sequences are validated as DNA on load: a cell
containing anything other than `ACGTN` is an error, not a wildcard.

> v1 identified samples with `re.compile(r"(P\d{4})")` in `main.py` lines 72 and
> 254. Of the sixteen samples in the NP163 16-plex run, seven — `P121`, `P122`,
> `P141`, `P143`, `S1361`, `S1387`, `S1398` — do not match that pattern. They
> were not reported as errors. They were not reported at all.

---

## 4. Commands

### `nplasmid demux`

Assigns each read to at most one sample.

| Option | Default | Notes |
|---|---|---|
| `--probe-len` | 20 | Probe length tiled along each signature. |
| `--probe-step` | 7 | Tiling step. The window flush with the signature's 3′ end is always included. |
| `--min-probe-hits` | 1 | Probe hits needed for one end to count as matched. |
| `--terminal-scan` | 50 | Fallback scan window for samples that declare none. |
| `--min-q` | 10.0 | Reads below this mean quality become `qfail`. |
| `--quality-definition` | `arithmetic_phred` | See [counting rules](#8-counting-rules). |
| `--absent-probe-policy` | `require_other_end` | What to do about a sample with only one signature. |
| `--allow-single-end-confident` | off | Treat a single matched end as a confident assignment. |

### `nplasmid classify`

Classifies reads against a FASTA of class-diagnostic regions whose headers
carry `class=`:

```
>P6_region1 class=P6 ref=pUC19_P6
ACGT...
>P7_region1 class=P7 ref=pUC19_P7
TTGC...
```

| Option | Default | Notes |
|---|---|---|
| `--min-aln` | 100 | Minimum alignment block length. |
| `--min-identity` | 0.95 | Minimum gap-compressed identity. |
| `--min-mapq` | 0 | **A value of 0 disables this filter.** With `--secondary` on, minimap2 gives MAPQ 0 to multi-mapping reads, so a non-zero value here changes results materially. Whatever you choose, it lands in the run manifest. |
| `--end-bases` | 0 | 0 analyses full-length reads; *n* > 0 takes *n* bases from each end for an equal-length comparison. |
| `--preset` | `map-ont` | minimap2 preset. **Use `map-pb` for PacBio data.** |
| `--paf` | — | Classify from an existing PAF instead of running minimap2. |

### `nplasmid release-check`

```bash
nplasmid release-check runs/demo --mode manuscript --json report.json
```

Exits 0 only if every required artefact in the contract exists and is non-empty.

### `nplasmid selftest`

Runs the bundled suite, including regression tests that reproduce each v1
defect before asserting it is gone.

---

## 5. What a run produces

```text
runs/demo/
├── demux/
│   ├── run_manifest.json          code hash, input hashes, tool versions, timings
│   ├── demux_summary.tsv          the five categories and the closure check
│   ├── per_sample_counts.tsv      reads actually written, per sample
│   ├── read_assignments.tsv       per-read address, orientation, probe hits
│   └── per_sample/                one FASTQ per manifest sample
├── classify/<sample>/
│   ├── run_manifest.json
│   ├── call_summary.tsv           class counts and the closure check
│   └── read_evidence.tsv          per-read evidence for every class
├── figures/
│   ├── *.pdf  *.png               every panel, vector and raster
│   └── *_source_data.tsv          the numbers behind every panel
├── contamination/
└── report/
    └── NPlasmid_seq_report.html   self-contained, images embedded
```

Every manifest sample gets a FASTQ **even when it received no reads**. An empty
file is evidence the sample was processed; an absent file is indistinguishable
from a sample the pipeline never saw.

Every figure writes a `*_source_data.tsv` beside it. A number that exists only
inside a PNG cannot be checked at revision time.

---

## 6. The output contract and the release gate

`configs/contract.yaml` declares, per output family, what a complete run must
produce. `nplasmid release-check` walks that declaration against a finished run
and exits non-zero if anything required is missing or empty.

```text
[figures]  8/8 present
    ok   fig1e_read_assignment    (1 file(s))
    ok   fig2b_detection          (1 file(s))
    ...
RELEASE CHECK PASSED: every required artefact is present.
```

Adding a panel to a paper means adding a line to the contract. An artefact that
is not in the contract is not part of the release; an artefact that is in the
contract cannot be skipped quietly.

> v1 printed a warning and carried on whenever a step failed or a module was
> absent (`main.py` lines 52, 184, 186, 220, 279, 289) and then printed
> `Pipeline completed successfully ✅` at line 291 regardless. A pipeline that
> reports success after skipping six of its ten steps is worse than one that
> crashes, because nobody has a reason to look.

---

## 7. How calls are made

**Addressing.** Both ends of a read are searched for the tiled probes of every
sample, in both orientations, and the better-supported orientation wins. A read
goes to exactly one sample or to none; it is never written to two samples'
files.

**Classification.** Alignments are *filtered first and ranked afterwards*:

```
exactly one class with qualifying evidence   → that class
no class with qualifying evidence            → ambiguous_none
two or more classes with qualifying evidence → ambiguous_multi
```

`ambiguous_*` reads are reported separately and are never counted as
misclassifications.

> v1.0.1 kept the single highest-ranked alignment per class and applied the
> thresholds to that survivor only (lines 366–372 and 382–389). A long,
> low-identity alignment therefore masked a shorter alignment from the same
> class that would have qualified. This both understates detection — qualifying
> evidence disappears and the read becomes `ambiguous_none` — and can
> manufacture a confident call, when a read that should have been
> `ambiguous_multi` loses one of its two qualifying classes to masking. The
> second direction is not conservative, which is why the order was changed
> rather than documented. `call_summary.tsv` now carries
> `n_reads_with_masked_evidence` so the size of the effect on real data is a
> measurement rather than an argument.

**Fail-closed matching.** A probe set that does not exist never counts as a
match.

> v1's `osearch` returned `True` when its probe list was empty
> (`demultiplex_reads.py` lines 173–175), so every absent criterion passed
> unconditionally. A sample whose manifest row left a field blank matched on
> that criterion for every read. For a method whose claim is specificity, a
> matcher that fails open is the most dangerous construct in the code base.

---

## 8. Counting rules

Two identities are asserted in code. A run that violates either one raises
rather than reporting.

```
demux:           total = confident + single_end + conflict + no_match + qfail
classification:  total = too_short + Σ(class counts) + ambiguous_multi + ambiguous_none
```

Counts are taken from the records actually written, never from the length of a
list that was supposed to be written.

> In v1, `write_fastq` built `lines = reads[:-2]` and then appended
> `reads[-1]`, which drops `reads[-2]`: for any sample with two or more reads,
> exactly one record is written to disk but `Demultiplex_stats.txt` reports the
> full count (`demultiplex_reads.py` lines 418–423). The two numbers were never
> compared. With a detection threshold of three reads, a contaminant class
> present at exactly three reads appears as two in the FASTQ while the summary
> says three — the bug lands precisely on the threshold that decides a call.
> `seqkit sample` was also launched from inside the still-open `with` block, so
> it could read a partially flushed file.

Every fraction states its numerator, denominator and eligible set, and returns
`NA` when the denominator is zero rather than `0`.

**Read quality.** `--quality-definition arithmetic_phred` (the default)
averages Phred scores, which is what the published analysis did.
`--quality-definition ont` uses the basecaller's definition,
`-10·log₁₀(mean(10^(-q/10)))`. By Jensen's inequality the ONT value is always
the lower of the two, so a `Q ≥ 10` gate on the arithmetic mean admits reads
whose ONT quality is below 10. Both are available; which one was used is in the
run manifest.

---

## 9. Reproducibility

Every run writes `run_manifest.json`:

- SHA-256 of every `.py` file in the installed package
- SHA-256, size and resolved path of every input
- version, path and SHA-256 of every external tool found
- the full command line, every parameter, start and end time
- SHA-256 of every declared output
- `status`, which is `running` until the run completes, so an interrupted run
  leaves evidence rather than a directory that looks finished

Nothing in this package writes to its own source tree.

> v1's `main.py` lines 228–238 rewrote `gridsearch_3params.py` in place before
> running it, in order to pass one string into it. That makes any hash of the
> code meaningless, breaks concurrent runs against each other, and — in the
> published repository — targets a file that does not exist.

---

## 10. Test data

`nplasmid selftest` runs the full suite on synthetic data generated in-process.
It needs no download, no external tools and no sequencing data, and it exercises
demultiplexing, classification, every figure, the HTML report and the release
gate end to end.

For a run on real data, see `docs/TEST_DATA.md`. Accessions are listed there
only once they have been verified to resolve.

> The v1 README advertised BioProject `PRJNA1347537`, sample "PacBio sequencing
> of pooled plasmids P6-P10", as the test dataset for a method presented as an
> Oxford Nanopore protocol — while `main.py` line 212 hard-coded `-p map-ont`.
> The download instructions contained the literal placeholder
> `prefetch SRRXXXXXXX`. The README also documented `contam_detect/`,
> `refinfo.yaml`, `Demuinfo.yaml`, `test_data/expected_outputs/` and
> `test_data/README_test_data.md`, none of which exist in the repository, and
> the command in §7.5 pointed at a path that is not there. Of the two internal
> notes committed alongside the scripts, one invoked a third entry point,
> `NPlasmid.py`, which does not exist either.

---

## 11. Upgrading from v1

v2 is a different program with a different interface. v1 is preserved at tag
[`v1.0.0`](https://github.com/XBlab-Bioinfo/NPlasmid-seq/tree/v1.0.0) and is
not maintained.

| v1 | v2 |
|---|---|
| `python main.py` with no arguments | `nplasmid <subcommand> --outdir ...` |
| exactly one `*.fastq.gz` in the repository root | `--fastq <path>` |
| outputs written into the clone | `--outdir <path>` |
| sample IDs matched by `P\d{4}` | `--manifest samples.tsv`, any identifier |
| edit `search_seq` in the source to change mode | command-line options |
| `Demultiplex_stats.txt` | `demux_summary.tsv` + `per_sample_counts.tsv`, with closure asserted |
| per-sample `seqkit watch` PDFs | `length_distribution` panel plus its source data |
| warnings, then "completed successfully" | `release-check`, non-zero on a missing required output |

Numbers will change. The read-loss fix alone changes every per-sample count,
and filter-then-rank changes classification for reads that had masked evidence.
Re-run rather than comparing to old outputs, and keep the old outputs for the
diff.

---

## 12. Citing

See [`CITATION.cff`](CITATION.cff). Please cite the paper and the archived
software release (DOI in `CITATION.cff`), not a branch name — `main` moves.

Licensed under the [MIT License](LICENSE).

---

## 13. 中文快速上手

NPlasmid-seq 用 Cas9-RNP 在质粒骨架的预定坐标上切开，切口两端形成的序列组合对该切点唯一，因此切点本身就是样本地址：不需要条形码，不需要单独的加索引 PCR，也不需要逐样本建库。

```bash
pip install "nplasmid-seq[plot]"

# 1. 按末端签名把 reads 归到各样本
nplasmid demux --fastq pool.fastq.gz --manifest samples.tsv --outdir runs/demo/demux

# 2. 对某个样本做序列分类
nplasmid classify --fastq runs/demo/demux/per_sample/P2045.fastq.gz \
                  --regions reference/P6_P7_specific_regions.fa \
                  --sample-uid P2045 --outdir runs/demo/classify/P2045

# 3. 缺任何一个必需产物就判为未通过
nplasmid release-check runs/demo --mode manuscript
```

几条需要知道的规则：

- **样本名写在 manifest 里**，不再用文件名正则去猜。任意 ID 都支持。
- **所有路径都是显式参数**，输出不会写回代码目录；同一份代码可以同时跑多个数据集。
- **计数必须闭合**：`总数 = confident + single_end + conflict + no_match + qfail`，不闭合就报错，不会继续往下走。
- **报告的数字来自实际写出的记录**，不是来自"本来打算写"的列表长度。
- **先过阈值再排序**。v1.0.1 是先排序再过阈值，一条长而低 identity 的比对会把同类中本来合格的短比对挡住；这既会漏掉真实检出，也可能把本该 `ambiguous_multi` 的 read 变成一个确定的单类判定。
- **探针缺失不等于匹配**。v1 的 `osearch` 在探针列表为空时返回 `True`，等于该项检查无条件通过。
- **缺产物就是失败**，不再是打一行警告然后在末尾打印"全部流程完成"。

`nplasmid selftest` 不需要测序数据、不需要外部软件，就能把分流、分类、全部图表、HTML 报告和发布闸门整条链路跑通。
