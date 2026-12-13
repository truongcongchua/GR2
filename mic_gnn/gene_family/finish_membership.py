#!/usr/bin/env python3
"""Wait for the current Panaroo run and import membership only on success."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

pid=int(sys.argv[1]); run=Path(sys.argv[2]); split=Path(sys.argv[3]); inventory=Path(sys.argv[4])
while True:
    try: os.kill(pid, 0)
    except ProcessLookupError: break
    time.sleep(30)
meta=run/'run_metadata.json'
if not meta.is_file() or json.loads(meta.read_text()).get('status') != 'success':
    print('Panaroo did not complete successfully; membership not imported.',flush=True)
    raise SystemExit(1)
cmd=[sys.executable, str(Path(__file__).with_name('import_panaroo.py')), '--presence', str(run/'panaroo/gene_presence_absence_roary.csv'), '--splits', str(split), '--inventory', str(inventory), '--output', str(run/'membership')]
subprocess.run(cmd, check=True)
print('Membership imported successfully.',flush=True)
