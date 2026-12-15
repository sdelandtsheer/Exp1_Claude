#!/usr/bin/env python
"""Controller entry point (protocol section 11). `python run.py` runs or resumes everything and always ends
by building the reports; `python run.py --finalise` only recomputes the gates and rebuilds figures and reports."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from spaceclones import controller  # noqa: E402

if __name__ == "__main__":
    st = controller.main(finalise_only="--finalise" in sys.argv)
    print(f"outcome: {st['outcome']}  direction: {st['direction']}")
