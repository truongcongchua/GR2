"""Drug representations for the multi-drug model: one-hot, class one-hot and molecular fingerprint.

SMILES come from PubChem (compound name lookup, isomeric SMILES) and are cached in drug_smiles.tsv, so
training needs neither network nor RDKit. Combination products use the sum of their component fingerprints
(otherwise ampicillin and ampicillin/sulbactam would be identical). Needs RDKit only to (re)build.
"""
import argparse, csv, json, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
GROUPS = {'carbapenem': ['imipenem', 'meropenem'],
          'cephalosporin': ['cefazolin', 'cefepime', 'cefoxitin', 'ceftazidime', 'ceftriaxone', 'cefuroxime_sodium'],
          'penicillin_inhibitor': ['ampicillin', 'ampicillin_sulbactam', 'piperacillin_tazobactam'],
          'monobactam': ['aztreonam'],
          'aminoglycoside': ['amikacin', 'gentamicin', 'tobramycin'],
          'fluoroquinolone': ['ciprofloxacin', 'levofloxacin'],
          'other': ['tetracycline', 'trimethoprim_sulfamethoxazole', 'nitrofurantoin']}
PUBCHEM_NAME = {'Cefuroxime sodium': 'cefuroxime'}   # salt counter-ion carries no pharmacology


def pubchem(name):
    url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s/property/IsomericSMILES,CanonicalSMILES/JSON' % urllib.parse.quote(name)
    p = json.load(urllib.request.urlopen(url, timeout=60))['PropertyTable']['Properties'][0]
    return p.get('IsomericSMILES') or p.get('SMILES') or p['CanonicalSMILES']


def main():
    a = argparse.ArgumentParser(); a.add_argument('--bits', type=int, default=1024); a = a.parse_args()
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    catalog = list(csv.DictReader((ROOT / 'mic_gnn/data/targets/antibiotic_catalog.tsv').open(), delimiter='\t'))
    smiles_path = HERE / 'drug_smiles.tsv'
    cache = {}
    if smiles_path.exists():
        cache = {r['component']: r['smiles'] for r in csv.DictReader(smiles_path.open(), delimiter='\t')}
    comps = sorted({c for r in catalog for c in (r['primary_component'], r['secondary_component']) if c})
    for c in comps:
        if c not in cache:
            cache[c] = pubchem(PUBCHEM_NAME.get(c, c)); time.sleep(.3)
        if Chem.MolFromSmiles(cache[c]) is None:
            raise ValueError('invalid SMILES for ' + c)
    with smiles_path.open('w') as f:
        f.write('component\tsmiles\tsource\n')
        for c in comps:
            f.write(f'{c}\t{cache[c]}\tPubChem name lookup ({PUBCHEM_NAME.get(c, c)})\n')
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=a.bits)
    drugs = [r['antibiotic_id'] for r in catalog]
    group_of = {d: g for g, ds in GROUPS.items() for d in ds}
    if set(group_of) != set(drugs):
        raise ValueError('group table does not cover the catalog')
    fp = np.zeros((len(drugs), a.bits), dtype=np.float32)
    for i, r in enumerate(catalog):
        for c in (r['primary_component'], r['secondary_component']):
            if c:
                fp[i] += np.log1p(gen.GetCountFingerprintAsNumPy(Chem.MolFromSmiles(cache[c])).astype(np.float32))
    names = list(GROUPS)
    group = np.zeros((len(drugs), len(names)), dtype=np.float32)
    for i, d in enumerate(drugs):
        group[i, names.index(group_of[d])] = 1
    # Tanimoto-like similarity on bits, to show what the molecular representation can share between drugs.
    b = (fp > 0).astype(np.float32); inter = b @ b.T; sim = inter / (b.sum(1)[:, None] + b.sum(1)[None] - inter)
    np.savez(HERE / 'drug_features.npz', drugs=np.array(drugs), onehot=np.eye(len(drugs), dtype=np.float32), group=group,
             group_names=np.array(names), mol=fp)
    print(json.dumps({'drugs': drugs, 'groups': names, 'bits': a.bits, 'mol_nonzero_bits': b.sum(1).astype(int).tolist()}))
    for i, d in enumerate(drugs):
        j = int(np.argsort(-sim[i])[1]); print(f'{d:32s} nearest by fingerprint: {drugs[j]} ({sim[i, j]:.2f})')


if __name__ == '__main__':
    main()
