#!/usr/bin/env python3
"""Build provenance-preserving MIC targets; no biological genome QC or training."""
import argparse
import collections
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CSV = Path('/media/data/biodataset/KlebsiellaPneumoniae/data_map.csv')
DEFAULT_GENOMES = Path('/media/data/biodataset/KlebsiellaPneumoniae/raw_data')
DEFAULT_S3 = ROOT / 'data/sources/source_table_S3.xlsx'
CSV_SHA = '3c08ea764764db16e0a69e80d6013b196133b22d0ad70bbcba9b35e0cf0a1876'
S3_SHA = '888eec311d771cf753f60bc965d9dda0e6f5f6be3a36d2e705ac8f11c0316f94'
S3_URL = 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-017-18972-w/MediaObjects/41598_2017_18972_MOESM2_ESM.xlsx'
ARTICLE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5765115/'
RULE_ID = 'mic_observed_censoring_v1'
HEADER = ['Genome', 'SRA ID', 'PATRIC ID', 'Antibiotic', 'Actual MIC', 'Predicted MIC']
COMBOS = {
    'Ampicillin/Sulbactam': ('Ampicillin', 'Sulbactam'),
    'Piperacillin/Tazobactam': ('Piperacillin', 'Tazobactam'),
    'Trimethoprim/Sulfamethoxazole': ('Trimethoprim', 'Sulfamethoxazole'),
}
NUM = r'(?:\d+(?:\.\d+)?|\.\d+)'
PATTERN = re.compile(rf'^\s*(<=|>=|<|>|=)?\s*({NUM})(?:\s*/\s*({NUM}))?\s*$')


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def parse_mic(raw, drug):
    """Return source-preserving fields; reject forms without a defined rule."""
    m = PATTERN.fullmatch(raw)
    if not m:
        raise ValueError('missing_actual_mic' if not raw.strip() else 'unrecognized_mic_format')
    op = m.group(1) or '='
    a, b = m.group(2), m.group(3)
    try:
        first = Decimal(a)
        second = Decimal(b) if b is not None else None
    except InvalidOperation as exc:
        raise ValueError('invalid_numeric_component') from exc
    if not first.is_finite() or first <= 0 or (second is not None and (not second.is_finite() or second <= 0)):
        raise ValueError('mic_component_not_positive_finite')
    if drug in COMBOS and second is None:
        raise ValueError('combination_missing_secondary_component')
    if drug not in COMBOS and second is not None:
        raise ValueError('unexpected_secondary_component')
    logval = format(math.log2(float(first)), '.17g')
    flags = []
    if drug == 'Trimethoprim/Sulfamethoxazole' and first == Decimal('0.5') and second == Decimal('9'):
        flags.append('secondary_0.5_9_differs_from_0.5_9.5_source_records')
    # Lower/upper inclusive flags for infinite bounds are blank: inclusion does not apply.
    if op == '=':
        typ, y, lo, hi, li, ui = 'exact', logval, logval, logval, 'true', 'true'
    elif op in ('<', '<='):
        typ, y, lo, hi, li, ui = 'left_censored', '', '-inf', logval, '', str(op == '<=').lower()
    else:
        typ, y, lo, hi, li, ui = 'right_censored', '', logval, 'inf', str(op == '>=').lower(), ''
    return {'comparison': op, 'primary_component_raw': a, 'secondary_component_raw': b or '',
            'observation_type': typ, 'log2_mic': y, 'log2_lower': lo, 'log2_upper': hi,
            'lower_inclusive': li, 'upper_inclusive': ui, 'review_flags': ';'.join(flags)}


def drug_id(name):
    return re.sub(r'[^a-z0-9]+', '_', name.lower()).strip('_')


def write_tsv(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n', extrasaction='raise')
        w.writeheader()
        w.writerows(rows)


def verify_source(csv_path, s3_path):
    import openpyxl
    csv_sha, s3_sha = sha256(csv_path), sha256(s3_path)
    if csv_sha != CSV_SHA or s3_sha != S3_SHA:
        raise ValueError('Input SHA-256 differs from the verified source; investigate and update rules, do not silently proceed')
    wb = openpyxl.load_workbook(s3_path, read_only=True, data_only=True)
    try:
        s3 = iter(wb.active.values)
        title, header = next(s3), next(s3)
        if list(header) != HEADER:
            raise ValueError('Unexpected S3 header')
        rows = []
        with csv_path.open(encoding='utf-8-sig', newline='') as f:
            reader = csv.DictReader(f)
            if reader.fieldnames != HEADER:
                raise ValueError('Unexpected CSV header')
            for r in reader:
                if reader.line_num != len(rows) + 2:
                    raise ValueError('CSV multiline record: source-row mapping needs review')
                source = next(s3, None)
                vals = tuple('' if x is None else str(x) for x in source) if source else None
                if vals != tuple(r[k] for k in HEADER):
                    raise ValueError(f'S3 mismatch at CSV line {reader.line_num}')
                rows.append((reader.line_num, r))
        if next(s3, None) is not None:
            raise ValueError('Extra S3 records')
    finally:
        wb.close()
    return rows, csv_sha, s3_sha


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--csv', type=Path, default=DEFAULT_CSV)
    ap.add_argument('--genome-dir', type=Path, default=DEFAULT_GENOMES)
    ap.add_argument('--s3', type=Path, default=DEFAULT_S3)
    args = ap.parse_args()
    existing_manifest = ROOT/'data/manifests/sample_manifest.tsv'
    if existing_manifest.exists():
        with existing_manifest.open(newline='', encoding='utf-8') as f:
            if any(row.get('qc_status') != 'pending' for row in csv.DictReader(f, delimiter='\t')):
                raise ValueError('Existing curated QC decisions detected; refusing to overwrite manifest and targets.')
    csv_path, genome_dir, s3_path = args.csv.resolve(), args.genome_dir.resolve(), args.s3.resolve()
    if not genome_dir.is_dir():
        raise ValueError(f'Genome directory is missing: {genome_dir}')
    rows, csv_sha, s3_sha = verify_source(csv_path, s3_path)
    drugs = sorted({r['Antibiotic'] for _, r in rows})
    if len(drugs) != 20 or len({drug_id(x) for x in drugs}) != len(drugs):
        raise ValueError('Expected 20 distinct antibiotics with unique canonical IDs')
    files = collections.defaultdict(list)
    for p in sorted(genome_dir.glob('*.fna')):
        if p.is_file():
            files[p.stem].append(p.resolve())
    pairs = collections.defaultdict(list)
    identities = collections.defaultdict(set)
    for line, r in rows:
        sid, drug = r['PATRIC ID'].strip(), r['Antibiotic'].strip()
        if not sid or not drug:
            raise ValueError(f'Missing ID or antibiotic at source row {line}')
        pairs[(sid, drug)].append((line, r))
        identities[sid].add((r['Genome'], r['SRA ID']))
    source_sample_count = len(identities)
    sample_ids = sorted(set(files) | set(identities))
    manifest, sample_lookup = [], {}
    for sid in sample_ids:
        paths = files[sid]
        reasons = []
        if len(paths) != 1:
            reasons.append('genome_missing' if not paths else 'multiple_genome_files')
        if len(identities[sid]) > 1:
            reasons.append('conflicting_source_identifiers')
        if not identities[sid]:
            reasons.append('no_source_mic_records')
        local_identity = next(iter(identities[sid])) if len(identities[sid]) == 1 else ('', '')
        row = {'sample_id': sid, 'genome_path': str(paths[0]) if len(paths) == 1 else '',
               'genome_sha256': sha256(paths[0]) if len(paths) == 1 else '', 'genome_count': len(paths),
               'genome_source': str(genome_dir), 'source_genome_id': local_identity[0], 'sra_id': local_identity[1],
               'qc_status': 'pending', 'genome_eligible': 'false' if reasons else 'pending',
               'pre_qc_genome_match': str(len(paths) == 1 and len(identities[sid]) == 1).lower(),
               'exclusion_reasons': ';'.join(reasons)}
        manifest.append(row)
        sample_lookup[sid] = row
    targets, conflicts = [], []
    for (sid, drug), records in sorted(pairs.items()):
        source_lines = [n for n, _ in records]
        r = records[0][1]
        reasons, parsed = [], {}
        if len(records) > 1:
            reasons.append('multiple_source_records_same_sample_drug')
            for n, dup in records:
                conflicts.append({'sample_id': sid, 'antibiotic': drug, 'source_row': n,
                                  'source_s3_row': n + 1, 'actual_mic_raw': dup['Actual MIC']})
        else:
            try:
                parsed = parse_mic(r['Actual MIC'], drug)
            except ValueError as exc:
                reasons.append(str(exc))
        if sample_lookup[sid]['pre_qc_genome_match'] != 'true':
            reasons.append('genome_or_identity_unresolved')
        target_ok = not reasons
        # No claim of final training eligibility until genome QC and graph checks.
        t = {'sample_id': sid, 'antibiotic_id': drug_id(drug), 'antibiotic': drug,
             'actual_mic_raw': r['Actual MIC'] if len(records) == 1 else '',
             'comparison': parsed.get('comparison', ''),
             'primary_component_raw': parsed.get('primary_component_raw', ''),
             'secondary_component_raw': parsed.get('secondary_component_raw', ''),
             'source_unit': 'ug/mL', 'normalized_unit': 'mg/L',
             'observation_type': parsed.get('observation_type', ''), 'log2_mic': parsed.get('log2_mic', ''),
             'log2_lower': parsed.get('log2_lower', ''), 'log2_upper': parsed.get('log2_upper', ''),
             'lower_inclusive': parsed.get('lower_inclusive', ''), 'upper_inclusive': parsed.get('upper_inclusive', ''),
             'source_csv': str(csv_path), 'source_csv_sha256': csv_sha,
             'source_row': ';'.join(map(str, source_lines)), 'source_s3_row': ';'.join(str(n+1) for n in source_lines),
             'source_s3_sha256': s3_sha, 'measurement_method': 'BD-Phoenix (publication-level)',
             'source_verification': 'entire_csv_matches_publication_table_s3',
             'target_status': 'ready_pending_genome_qc' if target_ok else 'excluded_pending_resolution',
             'pre_qc_target_eligible': str(target_ok).lower(), 'eligible_mic': 'pending' if target_ok else 'false',
             'review_flags': parsed.get('review_flags', ''), 'exclusion_reasons': ';'.join(reasons), 'target_rule_id': RULE_ID}
        targets.append(t)
    catalog = []
    for drug in drugs:
        first, second = COMBOS.get(drug, (drug, ''))
        catalog.append({'antibiotic_id': drug_id(drug), 'antibiotic': drug,
                        'primary_component': first, 'secondary_component': second,
                        'combination': str(bool(second)).lower(), 'target_component': first,
                        'target_component_rule': 'publication_first_component' if second else 'single_component',
                        'unit': 'mg/L', 'source_publication': ARTICLE})
    rules = {'rule_id': RULE_ID, 'schema_version': '1.0', 'source_csv': str(csv_path),
             'source_csv_sha256': csv_sha, 'source_s3': str(s3_path), 'source_s3_sha256': s3_sha,
             'source_s3_url': S3_URL, 'source_publication': ARTICLE, 'source_comparison': 'all six columns, all records and order',
             'measurement_method': 'BD-Phoenix, as described at study level; individual test QC not verified',
             'source_unit': 'ug/mL', 'normalized_unit': 'mg/L', 'unit_conversion': '1 ug/mL = 1 mg/L',
             'raw_mic_policy': 'Retain source string and comparison; do not use Predicted MIC as target or feature.',
             'comparison': {'no_sign': '=', '=': 'exact', '<': 'left_censored_open', '<=': 'left_censored_closed', '>': 'right_censored_open', '>=': 'right_censored_closed'},
             'domain': 'positive concentration; TSV log2 bounds use -inf and inf; blank inclusivity on infinite bounds',
             'log2_policy': 'log2 of primary component after normalization; exact only populates log2_mic',
             'combinations': {k: {'primary': v[0], 'secondary': v[1], 'target': 'first component; preserve second as reported'} for k,v in COMBOS.items()},
             'review_flag_policy': {'secondary_0.5_9_differs_from_0.5_9.5_source_records': 'flag source discrepancy for review, preserve both; first component rule is from publication; no correction inferred'},
             'review_flag_effect': 'informational; not an exclusion from preliminary primary-component targets; pending genome QC remains',
             'duplicates': 'exclude pair and store all source records in mic_target_conflicts.tsv; never select one as target',
             'missing_mic': 'absent pairs not fabricated; malformed or missing MIC excluded per pair',
             'eligibility': {'pre_qc_target_eligible': 'one source row, parseable source MIC, unique genome and consistent ID mapping',
                             'eligible_mic': 'pending for pre-QC eligible pairs; false if known excluded; final eligibility requires future genome QC and graph checks',
                             'qc_status': 'pending; no assembly quality or species validation in this phase'},
             'breakpoint_policy': 'No S/I/R filtering for MIC target; I included.',
             'loss_plan': {'status': 'proposed_not_implemented', 'name': 'Gaussian log2 MIC censored negative log likelihood',
                           'exact': 'normal density', 'left': 'normal CDF at upper bound',
                           'right': 'normal survival at lower bound', 'interval': 'CDF difference',
                           'training_aggregation': 'mean per antibiotic then macro mean; configure sampling consistently'},
             'source_file_integrity': 'exact SHA256 validated against prior S3 verification; genome SHA256 newly computed from bytes',
             'output_order': 'sample_id lexicographic, antibiotic source name lexicographic'}
    write_tsv(ROOT/'data/manifests/sample_manifest.tsv', manifest, list(manifest[0]))
    write_tsv(ROOT/'data/targets/mic_targets.tsv', targets, list(targets[0]))
    write_tsv(ROOT/'data/targets/antibiotic_catalog.tsv', catalog, list(catalog[0]))
    write_tsv(ROOT/'data/targets/mic_target_conflicts.tsv', conflicts,
              ['sample_id', 'antibiotic', 'source_row', 'source_s3_row', 'actual_mic_raw'])
    (ROOT/'data/targets/mic_target_rules.json').write_text(json.dumps(rules, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    counts = collections.Counter(t['observation_type'] or 'unparsed' for t in targets)
    raw_counts = collections.Counter((t['antibiotic'], t['actual_mic_raw'], t['observation_type']) for t in targets)
    distribution = [{'antibiotic': k[0], 'actual_mic_raw': k[1], 'observation_type': k[2], 'count': v}
                    for k,v in sorted(raw_counts.items())]
    write_tsv(ROOT/'reports/mic_distribution.tsv', distribution, ['antibiotic','actual_mic_raw','observation_type','count'])
    flag_counts = collections.Counter(flag for t in targets for flag in t['review_flags'].split(';') if flag)
    excluded = collections.Counter(reason for t in targets for reason in t['exclusion_reasons'].split(';') if reason)
    pre = sum(t['pre_qc_target_eligible'] == 'true' for t in targets)
    s = ['# Giai đoạn 1 — dữ liệu đích MIC nhiều kháng sinh', '',
         'Các bảng được tạo từ Actual MIC; Predicted MIC chỉ tham gia đối chiếu nguồn đầy đủ, không có trong đích hay đặc trưng.',
         '', f'- Genome trong manifest: **{len(manifest)}**; tất cả trạng thái QC: `pending`.',
         f'- Thuốc ứng viên: **{len(catalog)}**; dòng nguồn: **{len(rows)}**; cặp duy nhất: **{len(targets)}**.',
         f'- Cặp đạt kiểm tra nguồn/parse và ghép genome trước QC: **{pre}**; cặp chưa đạt: **{len(targets)-pre}**.',
         '- `eligible_mic=pending` là chưa thể chốt train: cần QC genome, graph và split. Không áp bộ lọc S/I/R.',
         f'- Số cặp không có dòng đo trong lưới genome có nguồn × thuốc: **{source_sample_count*len(drugs)-len(pairs)}**; không tạo dòng hay nhãn giả.',
         f'- Chuỗi không dấu (exact): **{counts["exact"]}**; có cận trên: **{counts["left_censored"]}**; có cận dưới: **{counts["right_censored"]}**; chưa parse: **{counts["unparsed"]}**.',
         '- Exact nghĩa là giá trị được báo không có dấu giới hạn; không khẳng định đo chính xác tuyệt đối.',
         f'- SHA-256 CSV: `{csv_sha}`; SHA-256 bảng S3: `{s3_sha}`; đối chiếu toàn bộ sáu cột, cùng thứ tự.',
         '- Nguồn công bố đơn vị µg/mL (= mg/L), phương pháp BD-Phoenix ở mức nghiên cứu; chưa kiểm chứng QC cho từng phép xét nghiệm.',
         '', '## Phân bố theo thuốc', '', '| Thuốc | Cặp | Exact | Cận trên | Cận dưới | Ngưỡng/giá trị thấp nhất | Ngưỡng/giá trị cao nhất | Đủ trước QC | Cần xem xét | Không có dòng đo* |', '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for drug in drugs:
        sub = [t for t in targets if t['antibiotic'] == drug]
        n = collections.Counter(t['observation_type'] for t in sub)
        numeric = [Decimal(t['primary_component_raw']) for t in sub if t['primary_component_raw']]
        low, high = (str(min(numeric)), str(max(numeric))) if numeric else ('—', '—')
        s.append(f'| {drug} | {len(sub)} | {n["exact"]} | {n["left_censored"]} | {n["right_censored"]} | {low} | {high} | {sum(t["pre_qc_target_eligible"] == "true" for t in sub)} | {sum(bool(t["review_flags"]) for t in sub)} | {source_sample_count-len(sub)} |')
    s += ['', '*Thiếu dòng đo tính trên các ID có ít nhất một bản ghi trong CSV; không suy nguyên nhân thiếu. Cột thấp nhất/cao nhất là số hoặc ngưỡng được báo theo mg/L, không phải MIC thật nhỏ nhất/lớn nhất khi có dấu giới hạn.', '',
          '## Cờ xem xét và lý do chưa đạt', '']
    if flag_counts:
        for flag,n in sorted(flag_counts.items()):
            s.append(f'- `{flag}`: **{n}** cặp. Nguồn S3 ghi `<=0.5/9`, trong khi các dòng khác ghi `<=0.5/9.5`. Không xác định được từ S3 vì sao khác; giữ cả hai nguyên văn. Đích thành phần đầu dùng theo bài gốc; cờ chưa tự loại cặp, cần đối chiếu nguồn phòng xét nghiệm nếu có.')
    else: s.append('- Không có cờ xem xét.')
    if excluded:
        for reason,n in sorted(excluded.items()): s.append(f'- `{reason}`: **{n}** cặp.')
    else: s.append('- Không có cặp bị loại ở bước kiểm tra nguồn/parse và ghép genome.')
    s += ['', '## Đọc các tệp', '',
          '- `data/manifests/sample_manifest.tsv`: một dòng/genome, SHA-256 được tính lại từ file.',
          '- `data/targets/mic_targets.tsv`: một dòng/cặp, giữ MIC gốc và cận log2; `-inf`/`inf` là cận vô hạn, ô trống là không áp dụng.',
          '- `data/targets/antibiotic_catalog.tsv` và `mic_target_rules.json`: ID thuốc, thành phần, nguồn và quy tắc tạo đích.',
          '- `reports/mic_distribution.tsv`: phân bố chi tiết MIC gốc theo thuốc. `data/targets/mic_target_conflicts.tsv`: bản ghi trùng khóa cần xử lý (có thể chỉ có header).',
          '- Thuốc phối hợp dùng thành phần đầu làm đích theo bài gốc, giữ thành phần thứ hai. Không tự sửa bất đồng ở cột nồng độ phụ.',
          '- Chưa thực hiện QC sinh học, kiểm tra loài, genome gần trùng, tạo graph, split hoặc huấn luyện. Một genome có nhiều thuốc không phải nhiều genome độc lập.',
          '', f'Nguồn: [Nguyen và cộng sự 2018]({ARTICLE}); [bảng S3]({S3_URL}); [đặc tả MIC](../../docs/DAC_TA_DU_DOAN_MIC.md).', '']
    (ROOT/'reports/bao_cao_giai_doan_1.md').write_text('\n'.join(s), encoding='utf-8')
    print(f'Genome={len(manifest)} pairs={len(targets)} pre-QC={pre} types={dict(counts)} flags={dict(flag_counts)} exclusions={dict(excluded)}')


if __name__ == '__main__':
    main()
