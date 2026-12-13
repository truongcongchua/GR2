"""Report train/validation-only results for positional M6, without opening test predictions."""
import argparse
import csv
import json
import statistics
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--features',type=Path,required=True)
    parser.add_argument('--baseline',type=Path,default=Path(__file__).resolve().parent/'m6_composition_seed42_44')
    args=parser.parse_args()
    new=json.loads((args.run/'results.json').read_text())
    old=json.loads((args.baseline/'results.json').read_text())
    audit=json.loads((args.features/'data_audit.json').read_text())
    meta=json.loads((args.features/'metadata.json').read_text())
    rows=[]
    for seed,r in new.items():
        if 'test' in r['metrics']:raise ValueError('expected train/validation-only run')
        for part in ('train','validation'):
            for name,obj in [('composition',old[seed]),('positional_variants',r)]:
                m=obj['metrics'][part]
                rows.append({'model':name,'seed':seed,'split':part,'best_epoch':obj['best_epoch'],
                    **{k:m[k] for k in ('samples','nll','exact_samples','exact_mae_log2','exact_EA')}})
    with (args.run/'comparison_trainval.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    lines=['# M6 với SNV trong CDS và event protein có vị trí','',
        'Chỉ đánh giá train/validation; không chấm lại test. Cùng các seed, cùng nhãn và split của baseline composition.','',
        '| Đặc trưng | Seed | Validation NLL | Validation MAE exact log2 | Validation EA exact | Epoch tốt nhất |',
        '|---|---|---:|---:|---:|---:|']
    for r in rows:
        if r['split']=='validation':lines.append(f"| {r['model']} | {r['seed']} | {r['nll']:.4f} | {r['exact_mae_log2']:.4f} | {r['exact_EA']:.1%} | {r['best_epoch']} |")
    lines+=['','Trung bình giữa seed (MAE/EA validation chỉ trên 13 mẫu exact):','']
    for name in ('composition','positional_variants'):
        group=[r for r in rows if r['model']==name and r['split']=='validation']
        lines.append(f"- {name}: NLL {statistics.mean(r['nll'] for r in group):.4f}; MAE {statistics.mean(r['exact_mae_log2'] for r in group):.4f}; EA {statistics.mean(r['exact_EA'] for r in group):.1%}.")
    lines+=['',f"Đầu vào: {len(audit['event_vocabulary'])} token event học từ train, {audit['event_descriptor_dim']} chiều descriptor event, {audit['node_dim']} descriptor node.",
        f"Có reference cho {meta['reference_nodes']} node. Xác thực dịch CDS: {meta['translation_verified']}/{meta['total_sequence_records']} bản ghi protein. Alignment không mơ hồ: {meta['alignment_unambiguous']}/{meta['total_sequence_records']}.",
        '', 'Đã thêm hai node porin theo annotation, cùng với đặc trưng vị trí, nên đây không phải ablation chỉ thay một yếu tố. Không suy nguyên nhân cải thiện từ so sánh này. Validation exact ít; không kết luận về test/unseen-lineage.',
        'SNV là khác biệt trong CDS so reference train cố định, không phải variant call toàn genome/reads. Protein ngắn/terminal gap không tự xác nhận cắt cụt sinh học hoặc mất chức năng.',
        '', 'Checkpoint và dự đoán train/validation nằm trong từng thư mục seed. Event, reference và provenance nằm trong thư mục feature.']
    (args.run/'RESULTS.md').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines))


if __name__=='__main__':main()
