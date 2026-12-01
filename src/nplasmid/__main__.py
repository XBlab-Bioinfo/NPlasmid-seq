"""``python -m nplasmid`` is the same as the ``nplasmid`` command."""

from __future__ import annotations

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
