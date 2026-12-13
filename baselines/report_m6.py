"""Summarize an M6 run and export metrics by lineage from saved predictions."""
import argparse
import csv
import json
import statistics
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    args = p.parse_args(); run = args.run
    results = json.loads((run/'results.json').read_text())
    audit = json.loads((run/'data_audit.json').read_text())
    config = json.loads((run/'config.json').read_text())
    if set(results)!=set(map(str,config['seeds'])):
        raise ValueError('training not complete for all configured seeds')
    with (run/'cohort.tsv').open() as f:
        lineage = {r['sample_id']:r['lineage'] for r in csv.DictReader(f,delimiter='\t')}
    with (run/'lineage_metrics.tsv').open('w') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['seed','split','lineage','samples','nll','exact_samples','exact_mae_log2','exact_EA'])
        for seed in results:
            grouped = {}
            with (run/f'seed{seed}/predictions.tsv').open() as source:
                for r in csv.DictReader(source,delimiter='\t'):
                    grouped.setdefault((r['split'],lineage[r['sample_id']]),[]).append(r)
            for (part,st),rows in sorted(grouped.items()):
                errors = [abs(float(r['mu'])-float(r['log2_lower'])) for r in rows if r['observation_type']=='exact']
                w.writerow([seed,part,st,len(rows),statistics.mean(float(r['nll']) for r in rows),len(errors),
                    statistics.mean(errors) if errors else '',
                    statistics.mean(e<=1 for e in errors) if errors else ''])
    lines = ['# Kết quả baseline M6 — meropenem','',
        f"M6 dùng node feature {audit.get('node_feature_type','esm')}, graph/AMR/VF kế thừa, {len(results)} seed, chọn checkpoint bằng validation NLL. Không tuning bằng test.",'',
        f"Cohort: {audit['samples']} mẫu; split {audit['split_counts']}. Test có {audit['observation_counts']['test']['exact']} exact/{audit['split_counts']['test']} mẫu; các mẫu còn lại có giới hạn đo.",'',
        '| Seed | Epoch tốt nhất | Validation NLL | Test NLL | Test MAE log2 (exact) | Test EA (exact) |',
        '|---|---:|---:|---:|---:|---:|']
    for seed,r in results.items():
        val = r['metrics']['validation']; test = r['metrics']['test']
        lines.append(f"| {seed} | {r['best_epoch']} | {val['nll']:.4f} | {test['nll']:.4f} | {test['exact_mae_log2']:.4f} | {test['exact_EA']:.1%} |")
    lines.extend(['','Mean ± SD giữa các seed:',''])
    for k in ('nll','exact_mae_log2','exact_EA'):
        vals = [r['metrics']['test'][k] for r in results.values()]
        sd = statistics.stdev(vals) if len(vals)>1 else 0.
        lines.append(f'- Test {k}: {statistics.mean(vals):.4f} ± {sd:.4f}.')
    lines.extend(['',f"{len(audit['lineages_crossing_splits'])} lineage giao giữa các tập: chưa là đánh giá unseen-lineage.",
        'Chưa có SNP/indel tường minh hoặc panel porin đầy đủ. Mô tả trình tự protein không thay thế SNP nucleotide.',
        'NLL trên censored đo xác suất phù hợp cận; không chứng minh MIC điểm chính xác. Không suy M6 mạnh hơn M4 khi chưa chạy đối chứng.',
        '', 'Chi tiết từng dòng: `lineage_metrics.tsv`. Checkpoint/predictions/history nằm trong từng thư mục seed.'])
    (run/'RESULTS.md').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines))


if __name__=='__main__':
    main()
