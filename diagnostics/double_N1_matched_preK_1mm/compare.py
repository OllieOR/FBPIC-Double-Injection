#!/usr/bin/env python3
"""Matched pre-K N1 density comparison."""
import sys
from pathlib import Path
if __package__ in (None,''):
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
    from diagnostics.double_N1_matched_preK_1mm.analysis.compare_analysis import main
else:
    from .analysis.compare_analysis import main
if __name__=='__main__':sys.exit(main())
