"""NPlasmid-seq: barcode-free pooled plasmid QC from long reads.

The public surface of this package is deliberately small.  Everything that a
workflow needs is reachable from :mod:`nplasmid.cli`; everything that a test
needs is reachable as a pure function from the submodules.

Design rules enforced throughout this package (see docs/ARCHITECTURE.md):

1.  No module reads or writes a path that is not derived from an explicit
    argument.  The repository directory is never an output directory.
2.  No module mutates shared state between samples.  Per-sample parameters
    travel in a :class:`~nplasmid.config.SampleSpec`, never on ``self``.
3.  Matching is *fail-closed*: an absent probe set never counts as a match.
4.  Every count that is reported is the count of records actually written.
5.  Every run emits a provenance manifest and is checked against an output
    contract before it may be called a release.
"""

__version__ = "2.0.0"

__all__ = ["__version__"]
