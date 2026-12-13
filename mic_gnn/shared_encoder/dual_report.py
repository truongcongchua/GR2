"""Summarize completed dual-branch validation runs and check paired cohorts."""
import argparse
import csv
import json
import statistics
from pathlib import Path
from dual_docs import update_plan

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--run', type=Path, required=True)
a = p.parse_args()
results = json.loads((a.run / 'results.json').read_text())
summary = json.loads((a.run / 'summary.json').read_text())
if set(results) != set('ABCD') or any(set(v) != {'42', '43', '44'} for v in results.values()):
    raise ValueError('need all four models and three seeds')
cohort = None
lines = ['# Đánh giá validation thăm dò: hai nhánh protein', '',
         'Cùng 1.137 mẫu train và 164 validation có nhãn; các số dưới là trung bình ba seed 42–44. Validation có 13 exact. Split không giữ riêng lineage và đã được sử dụng để chọn checkpoint/cấu hình; test thăm dò không được dùng ở lượt này.', '',
         '| Cấu hình | NLL ↓ | MAE exact log₂ ↓ | EA exact ↑ | Trung vị sigma validation | Tham số |',
         '|---|---:|---:|---:|---:|---:|']
for exp in 'ABCD':
    sigmas = []
    parameters = set()
    for seed in ('42', '43', '44'):
        result = results[exp][seed]
        parameters.add(result['parameters'])
        with (a.run / exp / ('seed'+seed) / 'predictions.tsv').open() as f:
            rows = [r for r in csv.DictReader(f, delimiter='\t') if r['split'] == 'validation']
        ids = {r['sample_id']: (r['observation_type'], r['log2_lower'], r['log2_upper']) for r in rows}
        if len(ids) != len(rows) or (cohort is not None and ids != cohort):
            raise ValueError('validation samples/labels differ')
        cohort = ids
        if abs(statistics.mean(float(r['nll']) for r in rows) - result['metrics']['validation']['nll']) > 1e-5:
            raise ValueError('NLL does not match predictions')
        sigmas.extend(float(r['sigma']) for r in rows)
    m = summary[exp]
    lines.append(f"| {exp} | {m['nll']['mean']:.4f} | {m['exact_mae_log2']['mean']:.3f} | {100*m['exact_EA']['mean']:.1f}% | {statistics.median(sigmas):.3f} | {next(iter(parameters))} |")
lines += ['', 'A: nhánh tập; B: nhánh STRING; C: hai nhánh, không có cạnh; D: hai nhánh, có cạnh. C–D dùng cùng kiến trúc và tham số; khác biệt có thể chịu biến thiên seed và quá trình chọn checkpoint. CNN cố định; không có vector AMR/VF riêng.', '',
          'Không rút kết luận chắc chắn từ 13 mẫu exact; kiểm tra từng seed và NLL theo loại nhãn trong `results.json`. Một tập độc lập theo lineage là cần thiết sau khi khóa thiết kế.', '']
(a.run / 'REPORT.md').write_text('\n'.join(lines))
update_plan(Path(__file__).resolve().parents[2] / 'docs/KE_HOACH_DO_AN.md', summary)
print('\n'.join(lines))
