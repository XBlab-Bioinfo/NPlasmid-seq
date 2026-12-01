# Test data

## Synthetic (no download, no external tools)

```bash
nplasmid selftest
python examples/run_example.py --outdir runs/example
nplasmid release-check runs/example --mode manuscript
```

This exercises demultiplexing, classification, every figure, the HTML report
and the release gate. It is what CI runs, so it cannot drift away from the
code.

## Real data

Before this section lists an accession, three things must be true, because the
v1 README failed all three:

1. **The accession resolves.** v1 instructed users to run
   `prefetch SRRXXXXXXX` — a literal placeholder.
2. **The platform matches.** v1 offered a PacBio dataset as the test case for a
   method presented as an Oxford Nanopore protocol, while `main.py` hard-coded
   `-p map-ont`. If a PacBio dataset is shipped, the documented command must
   pass `--preset map-pb`, and the README must say which platform the method
   was developed on.
3. **An expected-output baseline exists.** v1's README documented
   `test_data/expected_outputs/`, which was never committed, so there was
   nothing to compare a run against.

Fill in below once verified:

```text
BioProject:  <accession>
Run:         <SRR/ERR accession>
Platform:    <ONT R10.4.1 / PacBio ...>
FASTQ md5:   <checksum>
Command:     nplasmid demux --fastq ... --manifest ... --outdir ...
Baseline:    <path to the archived expected outputs and their checksums>
```
