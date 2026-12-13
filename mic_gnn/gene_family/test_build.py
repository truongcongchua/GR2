import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name('build.py')

class FamilyPipelineTest(unittest.TestCase):
    def test_train_only_reference_and_unknown_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp); (d / 'inv/samples').mkdir(parents=True)
            (d / 'splits.tsv').write_text('sample_id\tsplit\na\ttrain\nb\tvalidation\n')
            (d / 'members.tsv').write_text('sample_id\tprotein_id\tfamily_id\na\tp1\tfam1\n')
            seq = 'MKTAYIAKQRQISFVKSHFSRQDILDLICGKTKDFKELGIPVVMGGSAGKSTLLRMIAGKDVVVATDAGQEEYSAMRDQYMRTGEGF'
            for sid, entries in [('a', [('p1', seq, 'S1')]), ('b', [('p2', seq, 'S1'), ('p3', 'W' * 90, ''), ('p4', 'C' * 90, '')])]:
                with gzip.open(d / f'inv/samples/{sid}.tsv.gz', 'wt', newline='') as f:
                    w = csv.writer(f, delimiter='\t'); w.writerow(['sample_id','protein_id','aa_sequence','string_ids'])
                    for pid, s, st in entries: w.writerow([sid,pid,s,st])
            cmd = [sys.executable, str(SCRIPT), '--splits', str(d/'splits.tsv'), '--inventory', str(d/'inv'), '--train-membership', str(d/'members.tsv'), '--output', str(d/'out')]
            subprocess.run(cmd, check=True)
            with gzip.open(d/'out/protein_families.tsv.gz', 'rt') as f:
                rows = {r['protein_id']: r for r in csv.DictReader(f, delimiter='\t')}
            self.assertEqual(rows['p2']['family_id'], 'fam1')
            self.assertEqual(rows['p3']['family_status'], 'unknown')
            self.assertNotEqual(json.loads(rows['p3']['sequence_features']), json.loads(rows['p4']['sequence_features']))
            (d / 'members.tsv').write_text('sample_id\tprotein_id\tfamily_id\nb\tp2\tfam1\n')
            cmd[-1] = str(d/'bad')
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)

if __name__ == '__main__': unittest.main()
