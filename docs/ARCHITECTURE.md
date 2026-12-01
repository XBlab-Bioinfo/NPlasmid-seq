# Architecture

## Five rules

1. **No implicit paths.** Every input and output path is an argument. The
   repository directory is never a working directory. Two datasets need two
   `--outdir` values, not two clones.
2. **No shared mutable state between samples.** Per-sample parameters travel
   in a `SampleSpec`. Nothing is stashed on `self` during a setup loop and
   read back later, which is how v1 applied the last sample's scan window to
   every sample.
3. **Fail closed.** Absent evidence is never treated as supporting evidence.
   An absent probe set is not a match; a missing required output is not a
   success; a zero denominator is `NA`, not `0`.
4. **Report what happened, not what was planned.** Counts come from the writer,
   not from the length of the list that was handed to it. Closure identities
   are asserted in code.
5. **Every run is self-describing.** Code hash, input hashes, tool versions,
   command, parameters and output hashes go in `run_manifest.json`. Source is
   never modified by a run.

## Layout

```text
src/nplasmid/
├── io/fastq.py     the single strict FASTQ implementation
├── config.py       sample manifest and run parameters (frozen dataclasses)
├── demux.py        terminal-signature addressing
├── classify.py     class-diagnostic classification; PAF parsing is pure
├── provenance.py   run manifest, hashing, tool discovery
├── contract.py     output contract and the release gate
├── report.py       self-contained HTML
├── figures/
│   ├── theme.py    one visual system
│   └── panels.py   one function per panel, one source-data table per panel
└── cli.py          one entry point

configs/contract.yaml   what a complete run must produce
tests/                  regression tests that reproduce each v1 defect
```

## Testability

Anything that needs an external tool is split so that the logic is a pure
function and the subprocess is a thin wrapper:

- `classify.parse_paf` and `classify.call_read` take text and return calls, so
  the entire calling rule is tested without minimap2.
- `demux.assign_read` takes a `Read` and returns an `Assignment`, so addressing
  is tested without a FASTQ on disk.

This is why `nplasmid selftest` runs anywhere and why CI covers the calling
logic rather than only the plumbing.

## Extending

Adding an output means adding it to `configs/contract.yaml`. Adding a figure
means adding one function to `figures/panels.py` that writes its own
`*_source_data.tsv`. Adding a stage means adding a subcommand that opens a
`RunManifest`, does its work, asserts its closure identity, and finishes the
manifest.
