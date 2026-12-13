import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'build_gene_status.py'


class GeneStatusTest(unittest.TestCase):
    def test_present_uncertain_absent_and_failed(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            db = base / 'db' / 'v1' / 'AMRProt.fa'
            db.parent.mkdir(parents=True)
            db.write_text(''.join(f'>ref{i}|1|1|{s}|family\nAAA\n' for i, s in enumerate(['blaKPC-2', 'blaNDM-1', 'blaVIM-1', 'blaIMP-1', 'blaOXA-48'])))
            samples = base / 'samples.tsv'
            samples.write_text('sample_id\tgenome_eligible\tassembly_review_flags\nok\ttrue\t\nfailed\ttrue\t\n')
            folder = base / 'source' / 'ok'
            (folder / 'prokka').mkdir(parents=True)
            (folder / 'status.json').write_text(json.dumps({'sample_id': 'ok', 'annotation': 'success', 'amrfinder': 'success'}))
            (folder / 'amrfinder.log').write_text('Software version: 4\nDatabase version: v1\nAMRFinder combined translated and protein\n')
            (folder / 'prokka' / 'annotation.fna').write_text('>ctg\n' + 'A' * 1000 + '\n')
            (folder / 'amrfinder.tsv').write_text('Element symbol\tProtein id\tMethod\tContig id\tStart\tStop\tClosest reference accession\nblaKPC-2\tp1\tALLELEP\tctg\t200\t500\tref0\nblaNDM-1\tp2\tPARTIALP\tctg\t200\t500\tref1\nblaVIM-1\tp3\tALLELEP\tctg\t1\t200\tref2\n')
            out = base / 'out'
            subprocess.run([sys.executable, str(SCRIPT), '--samples', str(samples), '--source', str(base / 'source'), '--database', str(db), '--output', str(out)], check=True, capture_output=True, text=True)
            with (out / 'gene_states.tsv').open() as f:
                states = {(r['sample_id'], r['gene_id']): r for r in csv.DictReader(f, delimiter='\t')}
            self.assertEqual(states['ok', 'blaKPC']['state'], 'present')
            self.assertEqual(states['ok', 'blaNDM']['state'], 'unknown')
            self.assertEqual(states['ok', 'blaVIM']['state'], 'unknown')
            self.assertEqual(states['ok', 'blaIMP']['state'], 'not_detected')
            self.assertEqual(states['failed', 'blaKPC']['state'], 'unknown')
            self.assertEqual(states['failed', 'blaKPC']['quality_mask'], '0')
            with (out / 'evidence.tsv').open() as f:
                self.assertEqual(len(list(csv.DictReader(f, delimiter='\t'))), 3)


if __name__ == '__main__':
    unittest.main()
