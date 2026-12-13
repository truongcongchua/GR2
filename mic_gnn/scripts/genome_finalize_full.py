#!/usr/bin/env python3
"""Compile cohort QC, coordinate mapping, AMRFinder hit reviews and MIC-pair QC."""
import csv,json
from collections import Counter
from pathlib import Path
from cohort_selection import select_rows
R=Path(__file__).resolve().parents[1];S=R/'genome_processing';F=S/'full'
with (S/'assembly_metrics.tsv').open() as f: samples=list(csv.DictReader(f,delimiter='\t'))
with (S/'species_all/species_and_qc.tsv').open() as f: species={r['strain']:r for r in csv.DictReader(f,delimiter='\t')}
if set(species)!={r['sample_id'] for r in samples}:raise SystemExit('Species inventory incomplete')
samples=select_rows(samples)
qc=[]; porin=[]; totals=Counter()
with (F/'protein_coordinates.tsv').open('w',newline='') as mp,(F/'amrfinder_review.tsv').open('w',newline='') as hp:
 mw=csv.writer(mp,delimiter='\t',lineterminator='\n');mw.writerow(['sample_id','protein_id','contig_id','start','stop','strand'])
 hw=csv.writer(hp,delimiter='\t',lineterminator='\n');hw.writerow(['sample_id','element','type','method','protein_id','contig','start','stop','coverage','identity','reference','review_flags'])
 for sample in samples:
  sid=sample['sample_id'];p=F/sid;sp=species[sid];flags=[];stats={};status={};omp={'ompK35':[],'ompK36':[]}
  try:
   status=json.loads((p/'status.json').read_text())
   if status.get('annotation')!='success' or status.get('amrfinder')!='success':raise ValueError('annotation_or_amrfinder_incomplete')
   ids=[]
   with (p/'prokka/annotation.faa').open() as inp:
    for line in inp:
     if line.startswith('>'):ids.append(line[1:].split()[0])
   cds={};contigs={}
   with (p/'prokka/annotation.gff').open() as inp:
    for line in inp:
     if line.startswith('##sequence-region '):
      x=line.split();contigs[x[1]]=int(x[3])
     if line.startswith('##FASTA'):break
     if line.startswith('#'):continue
     x=line.rstrip('\n').split('\t')
     if len(x)!=9 or x[2]!='CDS':continue
     attr=dict(a.split('=',1) for a in x[8].split(';') if '=' in a);pid=attr['ID']
     if pid in cds:raise ValueError('duplicate_gff_id')
     cds[pid]=(x[0],int(x[3]),int(x[4]),x[6]);mw.writerow([sid,pid,x[0],x[3],x[4],x[6]])
   if len(ids)!=len(set(ids)) or set(ids)!=set(cds):raise ValueError('protein_cds_id_mismatch')
   stats['proteins']=len(ids);stats['hits']=0;hitflags=Counter()
   with (p/'amrfinder.tsv').open() as inp:
    for h in csv.DictReader(inp,delimiter='\t'):
     for gene in omp:
      if h['Element symbol'].lower().startswith(gene.lower()):omp[gene].append(h['Element symbol']+'|'+h['Method']+'|'+h['Contig id']+':'+h['Start']+'-'+h['Stop'])
     hf=[];contig=h['Contig id'];start=h['Start'];stop=h['Stop'];pid=h['Protein id']
     if contig not in contigs or not start.isdigit() or not stop.isdigit():hf.append('missing_coordinate')
     else:
      a,b=sorted([int(start),int(stop)])
      if a<1 or b>contigs[contig]:hf.append('invalid_coordinate')
      elif min(a-1,contigs[contig]-b)<=30:hf.append('within_30bp_contig_end')
      if pid in cds and (contig,a,b)!=cds[pid][:3]:hf.append('protein_coordinate_differs_from_cds')
     if pid not in ('NA','-','') and pid not in cds:hf.append('protein_id_not_in_prokka')
     for name,col in [('coverage','% Coverage of reference'),('identity','% Identity to reference')]:
      try:
       if float(h[col])<90:hf.append(name+'_lt_90_percent')
      except ValueError:hf.append(name+'_unavailable')
     for x in hf:hitflags[x]+=1
     stats['hits']+=1;hw.writerow([sid,h['Element symbol'],h['Type'],h['Method'],pid,contig,start,stop,h['% Coverage of reference'],h['% Identity to reference'],h['Closest reference accession'],';'.join(hf)])
   stats['hit_review_flags']=dict(hitflags);flags.extend(x for x in ('invalid_coordinate','missing_coordinate','protein_id_not_in_prokka','protein_coordinate_differs_from_cds') if hitflags[x])
  except (OSError,ValueError,KeyError,json.JSONDecodeError) as e:flags.append('processing_error:'+str(e))
  if sample['hash_match']!='true':flags.append('hash_mismatch')
  if sp['enterobacterales__species__species_match']!='strong':flags.append('species_match_not_strong')
  if status.get('amrfinder_organism')!='Klebsiella_pneumoniae':flags.append('species_not_confirmed_kpsc_for_amrfinder')
  if sp['general__contig_stats__QC_warnings']!='-':flags.append('kleborate_warning:'+sp['general__contig_stats__QC_warnings'])
  category='review' if flags else 'candidate_pending_final_qc';totals[category]+=1
  for gene,hits in omp.items():
   screened=status.get('amrfinder')=='success' and status.get('amrfinder_organism')=='Klebsiella_pneumoniae'
   callstatus='reported_variant' if hits else 'no_reported_variant' if screened else 'not_screened_or_unknown'
   porin.append([sid,gene,callstatus,';'.join(hits),'Does not establish gene absence or protein function'])
  qc.append({'sample_id':sid,'species':sp['enterobacterales__species__species'],'species_match':sp['enterobacterales__species__species_match'],'qc_category':category,'review_reasons':';'.join(flags),'annotation':status.get('annotation','not_run'),'amrfinder':status.get('amrfinder','not_run'),'protein_count':stats.get('proteins',''),'amr_plus_hits':stats.get('hits',''),'hit_review_flags':json.dumps(stats.get('hit_review_flags',{}),sort_keys=True),'genome_eligible':'pending'})
with (F/'porin_summary.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','gene','status','calls','interpretation']);w.writerows(porin)
fields=list(qc[0])
with (F/'genome_qc.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(qc)
by={r['sample_id']:r for r in qc}
with (R/'data/targets/mic_targets.tsv').open() as inp,(F/'mic_pair_qc.tsv').open('w',newline='') as out:
 reader=csv.DictReader(inp,delimiter='\t');w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','antibiotic_id','pre_qc_target_eligible','genome_qc_category','genome_review_reasons','eligible_mic'])
 for r in reader:
  q=by.get(r['sample_id']);w.writerow([r['sample_id'],r['antibiotic_id'],r['pre_qc_target_eligible'],q['qc_category'] if q else 'unknown',q['review_reasons'] if q else 'missing_genome','pending'])
(F/'qc_summary.json').write_text(json.dumps({'genomes':len(qc),'categories':dict(totals),'note':'Candidate and review are not final training eligibility; hit flags require interpretation.'},indent=2)+'\n')

report=R/'reports/bao_cao_giai_doan_2_toan_bo.md'
report.write_text('# Giai đoạn 2: tổng hợp phân tích toàn bộ\n\n'+
 f"Đã tổng hợp {len(qc)} genome. Số mẫu ứng viên chờ QC cuối: {totals['candidate_pending_final_qc']}; số cần rà soát: {totals['review']}. Đây không phải eligibility train.\n\n"+
 'Chi tiết QC và lỗi: `../genome_processing/full/genome_qc.tsv`; liên hệ đích MIC: `../genome_processing/full/mic_pair_qc.tsv`; tọa độ CDS/protein: `../genome_processing/full/protein_coordinates.tsv`; lời gọi cần rà soát: `../genome_processing/full/amrfinder_review.tsv`; trạng thái porin: `../genome_processing/full/porin_summary.tsv`.\n\n'+
 'Bắt buộc rà soát lỗi/cờ QC, các hit gần mép contig, độ phủ/identity thấp và khác biệt giữa công cụ. Phân tích toàn bộ sử dụng AMRFinderPlus, trong khi Kleborate AMR/porin chỉ được kiểm tra trên pilot. Chưa chứng minh hiệu năng dự đoán MIC hay eligibility graph; tiếp tục phân loại chưa xác định và trạng thái lỗi riêng.\n')
