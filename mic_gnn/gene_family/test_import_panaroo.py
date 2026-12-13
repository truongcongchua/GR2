import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name('import_panaroo.py')
HEADER = ['Gene','Non-unique Gene name','Annotation','No. isolates','No. sequences','Avg sequences per isolate','Genome Fragment','Order within Fragment','Accessory Fragment','Accessory Order with Fragment','QC','Min group size nuc','Max group size nuc','Avg group size nuc']

class ImportTest(unittest.TestCase):
    def test_membership_and_sample_leakage(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); (d/'inv/samples').mkdir(parents=True)
            (d/'split.tsv').write_text('sample_id\tsplit\na\ttrain\nb\ttest\n')
            with gzip.open(d/'inv/samples/a.tsv.gz','wt') as f: f.write('protein_id\np1\np2\n')
            with (d/'presence.csv').open('w',newline='') as f:
                w=csv.writer(f); w.writerow(HEADER+['a']); w.writerow(['family']+['']*13+['p1;p2;refound'])
            cmd=[sys.executable,str(SCRIPT),'--presence',str(d/'presence.csv'),'--splits',str(d/'split.tsv'),'--inventory',str(d/'inv'),'--output',str(d/'out')]
            subprocess.run(cmd,check=True)
            self.assertEqual((d/'out/train_membership.tsv').read_text().count('\n'),3)
            self.assertIn('refound',(d/'out/unmatched.tsv').read_text())
            with (d/'presence.csv').open('w',newline='') as f:
                w=csv.writer(f); w.writerow(HEADER+['a','b'])
            cmd[-1]=str(d/'bad')
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)

if __name__ == '__main__': unittest.main()
