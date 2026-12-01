# Changelog

## 2.0.0 — 2026-10-28

A rewrite. v1 is preserved at tag `v1.0.0` and is not maintained.

### Correctness

- **Demultiplexed FASTQ files were missing one read per sample.** `write_fastq`
  built `lines = reads[:-2]` then appended `reads[-1]`, dropping `reads[-2]`,
  while `Demultiplex_stats.txt` reported the full count. Every per-sample count
  in a v1 run is therefore one higher than the file beside it, for any sample
  with two or more reads. Counts now come from the writer, and a closure
  identity is asserted before anything is reported.
- **An absent probe set counted as a match.** `osearch` returned `True` on an
  empty probe list, so any criterion left blank in the metadata passed
  unconditionally. Matching is now fail-closed and governed by
  `--absent-probe-policy`.
- **Every sample was scanned with the last sample's window.** `is_complete`
  read `self.l_seq` / `self.r_seq`, which `prepare_grepseq` left holding the
  final sample's signatures. Windows are now per sample.
- **Reads were only tested in one orientation.** `if forward: ... elif
  reverse:` meant a read that matched the forward probe and then failed a
  later check was never tried reverse-complemented. Both orientations are now
  always evaluated and the better-supported one wins.
- **Probes were regular expressions.** They were passed to `re.search`, so a
  stray `.` in a spreadsheet cell matched any base. Signatures are validated as
  DNA on load and matched literally.
- **Classification ranked before filtering.** A long, low-identity alignment
  masked a shorter qualifying one from the same class. This both lost true
  detections and could turn an `ambiguous_multi` read into a confident
  single-class call. Filtering now precedes ranking, and
  `n_reads_with_masked_evidence` reports how often the old order would have
  differed.
- **Seven of sixteen NP163 samples were invisible.** Sample identity was
  `re.compile(r"(P\d{4})")`. It now comes from a manifest.
- **`seqkit sample` read a file that was still open.** It was launched inside
  the `with` block that was writing the file.

### Interface

- One installable package and one `nplasmid` command with explicit arguments,
  replacing `python main.py` with no arguments, a glob of the repository root,
  and a module-level global that had to be edited in the source.
- Outputs go to `--outdir`. Nothing is written into the source tree, and the
  pipeline no longer rewrites one of its own scripts before running it.
- A missing required output fails the run. v1 warned and then printed
  `Pipeline completed successfully` regardless.

### Reproducibility

- `run_manifest.json` per stage: code hash, input hashes, tool versions and
  hashes, full command, parameters, timings, output hashes, and a `status`
  that stays `running` until the stage completes.
- `configs/contract.yaml` declares every required artefact;
  `nplasmid release-check` enforces it.
- Every figure writes a `*_source_data.tsv`.
- Both read-quality definitions are available and the choice is recorded.

### Performance

Measured on 6,000 synthetic reads (24.3 Mbp) across 16 samples, against a
faithful reimplementation of the v1 shape doing identical work:

| | time | reads/s | Mbp/s |
|---|---|---|---|
| v1 shape | 2.05 s | 2,924 | 11.9 |
| v2 | 0.39 s | 15,368 | 62.3 |

Most of the gain is from reverse-complementing and quality-averaging only the
terminal windows instead of the whole read. Throughput from 4 to 256
multiplexed samples falls only from 26,900 to 10,200 reads/s.

### Packaging

- MIT `LICENSE` (v1 had none, so the published code was not legally reusable).
- `CITATION.cff`, a real `.gitignore`, GitHub Actions CI on Python 3.10–3.13.
- Installable dependency ranges. v1's documented `pip` line could not resolve
  (`pandas==2.1.1` with `numpy==2.1.3`), its `requirements.txt` failed to parse
  (`samtools=1.10`), and neither listed `matplotlib`, which `main.py` imported
  at module scope.
- The committed single-sample `NPlasmid_seq_report.html` and the two Chinese
  scratch notes with mojibake file names are not carried forward.
