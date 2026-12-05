#!/usr/bin/env python3
"""Complete N1 20%-versus-5% double-injection comparison."""
import sys
from pathlib import Path
if __package__ in (None,''):
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
    from diagnostics.double_N1_20_vs_5_vs_matched_1mm.analysis.compare_analysis import main
else:
    from .analysis.compare_analysis import main
if __name__=='__main__':sys.exit(main())
