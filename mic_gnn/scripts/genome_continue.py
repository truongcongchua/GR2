#!/usr/bin/env python3
"""Run full genome analysis and compile QC without requiring pilot results."""
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
for script in ('genome_collect_species.py', 'genome_full_analysis.py', 'genome_finalize_full.py'):
    subprocess.run([sys.executable, str(root / script)], check=True)
