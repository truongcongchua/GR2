"""Update only the marked validation-results block in the project plan."""
from pathlib import Path

START = '<!-- DUAL_VALIDATION_START -->'
END = '<!-- DUAL_VALIDATION_END -->'


def update_plan(path: Path, summary: dict):
    text = path.read_text()
    if text.count(START) != 1 or text.count(END) != 1 or text.index(START) >= text.index(END):
        raise ValueError('missing, duplicated or misplaced results markers')
    if set(summary) != set('ABCD'):
        raise ValueError('incomplete four-configuration summary')
    rows = []
    for name in 'ABCD':
        metrics = summary[name]
        rows.append(f"| {name} | {metrics['nll']['mean']:.4f} | {metrics['exact_mae_log2']['mean']:.3f} | {100 * metrics['exact_EA']['mean']:.1f}% |")
    content = '\n'.join([
        START,
        '**Kết quả validation hai nhánh:** trung bình ba seed 42–44, trên cùng 164 mẫu có nhãn; chỉ có 13 mẫu exact. Kết quả thăm dò, chưa kiểm chứng trên lineage mới.',
        '', '| Cấu hình | NLL ↓ | MAE exact log₂ ↓ | EA exact ↑ |',
        '|---|---:|---:|---:|', *rows, '',
        'A: nhánh tập; B: nhánh STRING; C: hai nhánh không cạnh; D: hai nhánh có cạnh. So sánh C–D chịu biến thiên seed và chọn checkpoint. NLL gồm nhãn exact/censored; MAE/EA exact có số mẫu nhỏ. Xem [báo cáo và kiểm tra cohort](../mic_gnn/shared_encoder/runs/dual_exploratory_seed42/REPORT.md).',
        END,
    ])
    path.write_text(text[:text.index(START)] + content + text[text.index(END)+len(END):])
