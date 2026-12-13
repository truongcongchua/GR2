"""Aggregate multi-drug runs: macro/micro NLL, per drug, per drug class, paired seeds, M0 marginal baseline, attention."""
import argparse, json, statistics, sys
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
import sir
from data import load_inputs
from mic_loss import normal_mic_nll
import importlib.util
_spec = importlib.util.spec_from_file_location('multidrug_train', HERE / 'train.py'); _t = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_t)
CONFIGS, MOSTLY_CENSORED = _t.CONFIGS, _t.MOSTLY_CENSORED

ORDER = list(CONFIGS)


def m0(data):
    """Per-drug normal fitted by censoring-aware MLE on train labels; NLL on validation."""
    res = {}
    for d, name in enumerate(data['drugs']):
        def pack(ids):
            L = [data['labels'][s] for s in ids if data['labels'][s]['mask'][d]]
            return [torch.stack([l[k][d] for l in L]) for k in ('kind', 'lo', 'hi')]
        tk, tl, th = pack(data['parts']['train']); vk, vl, vh = pack(data['parts']['validation'])
        mu = torch.tensor(float(tl[tk == 0].mean()) if (tk == 0).any() else 0., requires_grad=True); ls = torch.tensor(1., requires_grad=True)
        opt = torch.optim.LBFGS([mu, ls], max_iter=200, line_search_fn='strong_wolfe')
        def closure():
            opt.zero_grad(); loss = normal_mic_nll(mu.expand(len(tk)), ls.exp().expand(len(tk)), tk, tl, th).mean(); loss.backward(); return loss
        opt.step(closure)
        with torch.no_grad():
            res[name] = normal_mic_nll(mu.expand(len(vk)), ls.exp().expand(len(vk)), vk, vl, vh).mean().item()
    return res


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', type=Path, required=True); p.add_argument('--context', type=Path, required=True)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42'); a = p.parse_args()
    data = load_inputs(a.inputs, a.context, 'cpu'); drugs = data['drugs']
    base = m0(data)
    res = {}
    for c in ORDER:
        for f in sorted((a.run / c).glob('seed*/results.json')):
            r = json.loads(f.read_text()); res.setdefault(c, {})[r['seed']] = r
    ms = lambda xs: (statistics.mean(xs), statistics.stdev(xs) if len(xs) > 1 else float('nan'))
    L = ['# Kết quả G1 v2, 20 kháng sinh, split `exploratory_species_qc_seed42` (validation)\n',
         f"Validation: {len(data['parts']['validation'])} isolate, {sum(int(data['labels'][s]['mask'].sum()) for s in data['parts']['validation'])} cặp. Test chưa đọc. Chỉ số chính: macro NLL theo thuốc (thấp hơn tốt hơn). M0 macro = {statistics.mean(base.values()):.4f}.\n",
         '| Cấu hình | Pooling | Context | Thuốc | seed | macro NLL | macro (bỏ 3 thuốc gần toàn `>`) | micro NLL | MAE log2 (exact) | EA | epoch tốt nhất |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for c in ORDER:
        if c not in res: continue
        rs = list(res[c].values()); v = lambda k: [r['metrics']['validation'][k] for r in rs]
        f = lambda k: '%.3f ± %.3f' % ms(v(k))
        L.append(f"| `{c}` | {rs[0]['pooling']} | {rs[0]['context']} | {rs[0]['drug_representation']} | {len(rs)} | {f('macro_nll')} | {f('macro_nll_excluding_mostly_censored')} | {f('micro_nll')} | {f('macro_exact_mae_log2')} | {f('macro_exact_EA')} | {statistics.mean(r['best_epoch'] for r in rs):.0f} |")
    # Paired by seed against the set-only mean/max baseline and against attn_noedges / attn_shuffled.
    L += ['\n## So sánh cặp theo seed (hiệu macro NLL; âm = cấu hình đầu tốt hơn)\n', '| So sánh | hiệu trung bình | theo từng seed |', '|---|---|---|']
    for x, y in [('attn_set', 'meanmax_set'), ('attn_real', 'attn_set'), ('attn_real', 'attn_noedges'), ('attn_real', 'attn_shuffled'), ('meanmax_real', 'meanmax_set'),
                 ('attn_real', 'meanmax_real'), ('attn_real_group', 'attn_real'), ('attn_real_mol', 'attn_real'), ('attn_real_mol', 'attn_real_group'),
                 ('gate1_real', 'attn_set'), ('gate1_real', 'gate1_noedges'), ('gate1_real', 'gate1_shuffled'), ('gate1_real', 'attn_real'),
                 ('gate2ir_real', 'attn_set'), ('gate2ir_real', 'gate2ir_noedges'), ('gate2ir_real', 'gate2ir_shuffled'), ('gate2ir_real', 'attn_real'),
                 ('gate2ir_real', 'gate1_real')]:
        if x in res and y in res:
            seeds = sorted(set(res[x]) & set(res[y]))
            d = [res[x][s]['metrics']['validation']['macro_nll']-res[y][s]['metrics']['validation']['macro_nll'] for s in seeds]
            if d: L.append(f"| `{x}` − `{y}` | {statistics.mean(d):+.4f} | {', '.join('%s: %+.4f' % (s, e) for s, e in zip(seeds, d))} |")
    L += ['\n## NLL theo thuốc (trung bình seed; M0 = phân bố biên train)\n', '| Thuốc | M0 | ' + ' | '.join(f'`{c}`' for c in ORDER if c in res) + ' |', '|---|---|' + '---|'*len([c for c in ORDER if c in res])]
    for d in drugs:
        L.append(f'| {d} | {base[d]:.3f} | ' + ' | '.join('%.3f' % statistics.mean(r['metrics']['validation']['per_drug'][d]['nll'] for r in res[c].values()) for c in ORDER if c in res) + ' |')
    L += ['\n## Số exact và MAE/EA theo thuốc (cấu hình `attn_real`)\n', '| Thuốc | cặp | exact | MAE log2 | EA |', '|---|---|---|---|---|']
    if 'attn_real' in res:
        for d in drugs:
            pd = [r['metrics']['validation']['per_drug'][d] for r in res['attn_real'].values()]
            mae = [x['exact_mae_log2'] for x in pd if x['exact_mae_log2'] is not None]; ea = [x['exact_EA'] for x in pd if x['exact_EA'] is not None]
            L.append(f"| {d} | {pd[0]['samples']} | {pd[0]['exact_samples']} | {'%.2f' % statistics.mean(mae) if mae else '—'} | {'%.2f' % statistics.mean(ea) if ea else '—'} |")
    groups = {}
    npz = np.load(HERE / 'drug_features.npz')
    for i, d in enumerate(drugs):
        groups.setdefault(str(npz['group_names'][int(npz['group'][i].argmax())]), []).append(d)
    L += ['\n## Macro NLL theo nhóm thuốc\n', '| Nhóm | M0 | ' + ' | '.join(f'`{c}`' for c in ORDER if c in res) + ' |', '|---|---|' + '---|'*len([c for c in ORDER if c in res])]
    for g, ds in groups.items():
        L.append(f'| {g} ({len(ds)}) | {statistics.mean(base[d] for d in ds):.3f} | ' + ' | '.join('%.3f' % statistics.mean(statistics.mean(r['metrics']['validation']['per_drug'][d]['nll'] for d in ds) for r in res[c].values()) for c in ORDER if c in res) + ' |')
    for c in ('attn_real',):
        if c in res:
            L += [f'\n## Attention của `{c}` (validation, trung bình seed): khối lượng attention so với tỉ lệ node\n', '| Thuốc | trên node G1 | tỉ lệ node G1 | trên node AMR | tỉ lệ node AMR | trên node MGE | gene hay đứng top-1 trong G1 (seed 42) |', '|---|---|---|---|---|---|---|']
            for d in drugs:
                A = [r['attention'][d] for r in res[c].values()]; m = lambda k: statistics.mean(x[k] for x in A)
                top = ', '.join(f'{l} ({n})' for l, n in res[c][min(res[c])]['attention'][d]['top1_labels_in_context'][:3])
                L.append(f"| {d} | {m('attention_mass_on_context_nodes'):.3f} | {m('context_node_fraction'):.3f} | {m('attention_mass_on_amr_nodes'):.3f} | {m('amr_node_fraction'):.4f} | {m('attention_mass_on_mge_nodes'):.3f} | {top} |")
    L += ['\n## Theo dõi làm mịn: cosine giữa hai gene kề nhau (validation, trung bình seed) và độ mở cổng\n', '| Cấu hình | cosine trước | cosine sau | cổng trung bình |', '|---|---|---|---|']
    for c in ORDER:
        if c in res and res[c][min(res[c])].get('context_stats'):
            cs = [r['context_stats'] for r in res[c].values()]
            gates = [x['mean_gate'] for x in cs if x.get('mean_gate') is not None]
            L.append(f"| `{c}` | {statistics.mean(x['adjacent_cosine_before'] for x in cs):.3f} | {statistics.mean(x['adjacent_cosine_after'] for x in cs):.3f} | {('%.3f' % statistics.mean(gates)) if gates else '—'} |")
    # Stratify each drug class by presence of ITS mechanism gene (genome-derived AMRFinder flags), all drugs
    mech = {'carbapenem': ('sub_CARBAPENEM',), 'cephalosporin': ('sub_CEPHALOSPORIN',), 'penicillin_inhibitor': ('amr_BETA-LACTAM',), 'monobactam': ('amr_BETA-LACTAM',),
            'aminoglycoside': ('amr_AMINOGLYCOSIDE',), 'fluoroquinolone': ('amr_QUINOLONE',), 'other': ('amr_TETRACYCLINE', 'amr_SULFONAMIDE', 'amr_TRIMETHOPRIM')}
    nfeat = data['ctx_meta']['node_features']
    has = {g: {s: bool(any((data['ctx'][s]['node_feat'][:, nfeat.index(f)].float() > 0).any() for f in fs)) for s in data['parts']['validation']} for g, fs in mech.items()}
    drug_group = {d: g for g, ds in groups.items() for d in ds}
    cols = [c for c in ORDER if c in res]
    L += ['\n## NLL theo nhóm thuốc, tách theo có/không gene cơ chế của chính nhóm (AMRFinder, trung bình seed)\n', '| Nhóm | gene | n isolate-thuốc | ' + ' | '.join(f'`{c}`' for c in cols) + ' |', '|---|---|---|' + '---|'*len(cols)]
    import csv as _csv
    pred = {}
    for c in cols:
        acc = {}
        for r in res[c].values():
            f = a.run / c / f"seed{r['seed']}" / 'predictions.tsv'
            for row in _csv.DictReader(f.open(), delimiter='\t'):
                if row['split'] == 'validation':
                    acc.setdefault((row['sample_id'], row['drug']), []).append(float(row['nll']))
        pred[c] = {k: statistics.mean(v) for k, v in acc.items()}
    for g in mech:
        for flag in (True, False):
            keys = [(s, d) for (s, d) in pred[cols[0]] if drug_group[d] == g and has[g][s] == flag]
            if not keys: continue
            # macro over drugs of the group within the stratum
            def stratum(c):
                per = {}
                for k in keys:
                    if k in pred[c]: per.setdefault(k[1], []).append(pred[c][k])
                return statistics.mean(statistics.mean(v) for v in per.values())
            L.append(f"| {g} | {'có' if flag else 'không'} | {len(keys)} | " + ' | '.join('%.3f' % stratum(c) for c in cols) + ' |')
    # ---- Table 2 style: VME / ME per method (Ryu et al., Sci Rep 2024). Truth = supplied S/I/R (I excluded); prediction = rounded mu vs CLSI 2017.
    labels, bp = sir.load()
    ref = {}
    for line in (HERE / 'paper_table2_reference.tsv').read_text().splitlines()[2:]:
        p = line.split('\t'); ref[p[0]] = p[1:]
    vm = {}
    for c in cols:
        vm[c] = {}
        for r in res[c].values():
            f = a.run / c / f"seed{r['seed']}" / 'predictions.tsv'
            pairs = [(row['sample_id'], row['drug'], float(row['mu'])) for row in _csv.DictReader(f.open(), delimiter='\t') if row['split'] == 'validation']
            for k, v in sir.vme_me(pairs, labels, bp).items():
                vm[c].setdefault(k, []).append(v)
    fmt = lambda xs, key: ('%.3f' % statistics.mean(x[key] for x in xs)) if xs and not any(x[key] != x[key] for x in xs) else 'NaN'
    first = vm[cols[0]]
    rows_order = ['All'] + [d for d in drugs if d in first]
    head = ['Antibiotic', 'R (val)', 'S (val)', 'XGBoost VME', 'XGBoost ME', '8-mer CNN VME', '8-mer CNN ME', '10-mer CNN VME', '10-mer CNN ME'] + [f'{c} {m}' for c in cols for m in ('VME', 'ME')]
    table = []
    for k in rows_order:
        n = first[k][0]
        p = ref.get(k, ['', '', '', '', '', '', '', ''])
        table.append([k, str(n['n_R']), str(n['n_S'])] + p[2:] + [x for c in cols for x in (fmt(vm[c].get(k, []), 'vme'), fmt(vm[c].get(k, []), 'me'))])
    (a.run / 'table2_vme_me.tsv').write_text('\n'.join('\t'.join(r) for r in [head] + table) + '\n')
    L += ['\n## Bảng kiểu Table 2 (VME, ME), validation, trung bình 3 seed\n',
          'VME = tỉ lệ isolate kháng (R) bị dự đoán nhạy (S); ME = tỉ lệ isolate nhạy bị dự đoán kháng. Nhãn thật là nhãn S/I/R có sẵn (CLSI 2017, BD Phoenix), **bỏ nhóm I**; dự đoán lấy μ làm tròn về nấc pha loãng gần nhất rồi so với ngưỡng CLSI 2017 (`mic_gnn/data/targets/sir_breakpoints.tsv`); dự đoán I không tính là lỗi. 3 cột XGBoost/8-mer/10-mer CNN chép từ Table 2 của bài (CLSI 2023, toàn bộ dữ liệu), chỉ để tham chiếu, không so trực tiếp. `NaN` = không có mẫu ở mẫu số. Bản đầy đủ: `table2_vme_me.tsv`.\n',
          '| ' + ' | '.join(head) + ' |', '|' + '---|'*len(head)] + ['| ' + ' | '.join(r) + ' |' for r in table]
    low = [k for k in rows_order[1:] if first[k][0]['n_S'] < 10 or first[k][0]['n_R'] < 10]
    L.append('\nThuốc có dưới 10 isolate R hoặc S ở validation (VME/ME rất nhiễu): ' + ', '.join(f"{k} (R={first[k][0]['n_R']}, S={first[k][0]['n_S']})" for k in low) + '.')
    (a.run / 'analysis.md').write_text('\n'.join(L)+'\n'); print('\n'.join(L))


if __name__ == '__main__':
    main()
