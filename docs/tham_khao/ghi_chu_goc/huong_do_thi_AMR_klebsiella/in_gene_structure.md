# Structure-aware / residue-level interaction models for gyrA/parC (QRDR) and other AMR genes

Note: several fetches were blocked (PMC 'browser check', 429s, a 10MB limit). Claims marked [search-snippet] come from search-result summaries, not from a page I opened. Claims marked [fetched] come from a page I read.

## Q1. Epistasis / non-additive effects among QRDR mutations on ciprofloxacin/levofloxacin MIC

### Takeaway
Strong, well-documented non-additivity exists in E. coli isogenic data: parC S80I does nothing alone but adds a lot on a gyrA background, and high-level resistance needs gyrA double plus parC. For Klebsiella I found only cohort-level counts (more QRDR mutations = higher MIC); no isogenic or interaction-term analysis.

### Cited Findings
- E. coli K-12 isogenic panel: single gyrA S83L and D87N raised MIC 24-fold and 16-fold; parC S80I alone "had no effect on MIC"; triple mutant (S83L, D87N, parC S80I) reached MIC 32. [fetched] — [Marcusson 2009 PLoS Pathog](https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1000541)
- Same paper: parC mutations were only selected after a prior gyrA mutation; adding parC S80I to a gyrA+marR+acrR background raised MIC >40-fold and growth fitness 5-10% per generation; spontaneous parC S80R/E84K in that background raised MIC 0.75 -> >32 ug/mL. [fetched] — same URL
- Older E. coli isogenic work: parC S80I phenotype depends on at least one gyrA mutation; high-level resistance (cip MIC >4 ug/mL) required gyrA double mutation plus one parC mutation. [search-snippet; page blocked, PMC89219 not opened] — [PMC89219](https://pmc.ncbi.nlm.nih.gov/articles/PMC89219)
- Clinical E. coli: gyrA S83L+D87N+parC S80I is the most common genotype (37%, 73/195); S83L with S80I in 79% (154/195). [search-snippet] — [PMC5400412](https://pmc.ncbi.nlm.nih.gov/articles/PMC5400412)
- Klebsiella cohort: 29 of 31 isolates with cip MIC >=32 had 2-3 mutations across gyrA and parC; MIC 4 isolates had 0-1 gyrA mutations; no correlation of MIC with PMQR gene count. [search-snippet] — [BMC Microbiol 2024](https://link.springer.com/10.1186/s12866-024-03383-5)
- CRKP bloodstream China: 70.5% (105/149) had >=2 gyrA mutations plus parC; none of 31 cip-susceptible had QRDR mutations. [search-snippet] — [PMC8173869](https://pmc.ncbi.nlm.nih.gov/articles/PMC8173869)
- Genome Medicine 2026 (12,167 Klebsiella species complex isolates): rule-based classifier counting QRDR mutations in gyrA/parC plus PMQR predicts cip phenotype reasonably; authors note lack of systematic data on determinants alone and in combination. [search-snippet] — [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2025.09.24.678318.full.pdf); DOI 10.1186/s13073-026-01785-w (not opened)
- Strong epistasis for a different drug (gepotidacin): GyrA D82N + ParC D79N gave >2000-fold increase while singles had little effect (D82N ~2-fold, D79N none). Search results conflict on organism (first said K. pneumoniae, the Nyerges/Pal work appears to be E. coli); treat organism as unverified. Preprint number; published version unchecked. [search-snippet] — [bioRxiv 495630](https://www.biorxiv.org/content/10.1101/495630.full.pdf)
- No isogenic gyrA 83+87 vs parC 80 MIC grid in Klebsiella found.

### Inferences
- parC S80I is a classic "gated" effect (zero alone, large with gyrA): a model with only additive per-mutation terms in log2 MIC would mispredict; a gyrA-count x parC interaction or a tree model captures it.
- In practice much of this is captured by simple counts of QRDR mutations (the Genome Medicine rule), so the realistic gain from explicit pairwise modelling is likely small over a count/interaction baseline.

### Gaps
- No Klebsiella-specific isogenic MIC data or fitted interaction coefficients (effect sizes) for 83+87+80/84.
- PMC89219 and the PMC cohort papers could not be opened; numbers from them are snippets.
- Levofloxacin-specific epistasis data not found.

## Q2. ML/GNN with residue-level or structure features vs catalogue/additive baselines, esp. unseen mutations

### Takeaway
Evidence is thin and mostly TB-focused, preprint-level, and shows "matches or modestly exceeds" tabular baselines, not clear superiority. For E. coli ciprofloxacin, a 4-feature additive-ish model already does very well. No paper found testing structure graphs on gyrA/parC pairs in Enterobacterales.

### Cited Findings
- E. coli cip MIC (704 genomes): random forest ranked gyrA 87, gyrA 83, parC 80, qnrS1 as top four; linear regression on those four gave ACC-2 0.650, ACC-4 0.929, R2 0.918 (RF: 0.658/0.944/0.932); no interaction/epistasis analysis reported; weaker at high MIC; 2 very major errors for linear vs 0 for RF. [fetched] — [Pataki 2020 Sci Rep, PMC7490380](https://pmc.ncbi.nlm.nih.gov/articles/PMC7490380/)
- AMRscope (ESM2 embeddings of single mutations): accuracy 0.88, F1 0.87, MCC 0.75 on random splits; tests with unseen organisms/genes; species include M. tuberculosis and P. aeruginosa; preprint. [fetched abstract] — [Wood et al. bioRxiv 2025](https://www.biorxiv.org/content/10.1101/2025.09.12.672331.full.pdf) (full text exceeded size limit; per-split numbers unverified; RpoB F1 0.71 is from a search snippet)
- FARM (UMass): structure context + energy + PLM + AAIndex features trained on 345 labelled WHO-catalogue mutations (TB). [search-snippet; not opened] — [FARM](https://sage.cs.umass.edu/publication/tasmin_farm/tasmin_farm.pdf)
- PncA GCN (TB pyrazinamide, 3D structure graph): F1 81.6%, sens 81.6%, spec 80.4%; "matched or exceeded" traditional ML; ablation says graph connectivity and node features both matter; unseen-position splits run but results not in abstract; small data, proof of concept. [fetched abstract] — [Oxford ORA](https://ora.ox.ac.uk/objects/uuid:d6d5e248-0769-450c-b9b3-258d81432e13), [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.10.28.685176.full.pdf)
- Structure-aware ARG classification with GNN on AlphaFold structures (NeurIPS 2022 workshop; gene-level classification, not mutation MIC). [search-snippet] — [nips.cc](https://nips.cc/virtual/2022/57994)
- Oxford DPhil thesis mentions a GCN for fluoroquinolone resistance in E. coli, authors say needs more testing. [search-snippet; unverified] — [ORA](https://ora.ox.ac.uk/objects/uuid:e7eabc9a-b052-4e84-bedc-9fa0fc66aa1e/files/dp8418p131)

### Inferences
- For the QRDR, only ~3-6 positions matter and are all known; unseen-mutation generalisation matters little in Klebsiella FQ, so structure/PLM gains are most plausible for rarer genes (porins, ompK, regulators), not gyrA/parC.
- A 3D contact graph over ~6 hot positions adds little information beyond position identity; most proposed gain is for pairwise terms, which a plain interaction feature can supply.

### Gaps
- No peer-reviewed study showing a residue-contact GNN beating catalogue+additive baselines on MIC in Enterobacterales.
- I could not retrieve full unseen-mutation numbers for AMRscope, PncA GCN or FARM. One search (TB structure GNN) was refused by the tool, so TB coverage is incomplete.

## Q3. Structures for K. pneumoniae GyrA/ParC and contact derivation

### Takeaway
AlphaFold models exist for K. pneumoniae topoisomerase IV/ParC and plausibly GyrA; a PDB entry for K. pneumoniae MGH 78578 topo IV exists. Reference GyrA accession not confirmed.

### Cited Findings
- UniProt A6TG01 = GyrB, K. pneumoniae MGH 78578, 804 aa. [search-snippet] — [InterPro](https://www.ebi.ac.uk/interpro/api/protein/UniProt/A6TG01/?format=tsv)
- UniProt A6TE12 (ParC, MGH 78578) linked to PDB 9KGT; AF-A0A0H3GXR1 = topo IV subunit A (HS11286 strain). [search-snippet] — [RCSB 9KGT](https://www.rcsb.org/structure/9KGT), [AF-A0A0H3GXR1](https://www.rcsb.org/structure/AF_AFA0A0H3GXR1F1)
- Possible GyrA: AF_A0A0H3H0Y6, 877 aa, strain KP13; unconfirmed. [search-snippet] — [target2 db](https://target2.infra.cluster.qb.fcen.uba.ar/protein/37024)
- AlphaFold DB API works: AF-P0AES6-F1 (E. coli GyrB), model_v6. [fetched] — [AlphaFold API](https://alphafold.ebi.ac.uk/api/uniprot/summary/P0AES6.json)

### Inferences
- Contacts: take heavy-atom/C-beta distance <8 A (or <10 A) from the AlphaFold/PDB model; QRDR residues (GyrA 83, 87; ParC 80, 84) lie in the DNA-gyrase interface near the quinolone binding pocket, which is only visible in drug-bound complexes (not in apo AlphaFold). GyrA-ParC are different proteins, so cross-protein contacts need a gyrase/topo IV complex or a shared-ligand-pocket definition. (Domain knowledge, not verified at a source here.)

### Gaps
- Exact reference GyrA UniProt/AF ID; drug-bound quinolone-gyrase PDB IDs not verified.

## Q4. Pitfalls: catalogue positions as lineage fingerprints; reference allele being the resistant one

### Takeaway
No source found directly documenting these in Klebsiella; they follow from the data above and from your project's own findings.

### Cited Findings
- Cip resistance in Klebsiella is largely clonal/sequential stepwise accumulation of QRDR mutations (e.g. 70.5% of CRKP with >=2 gyrA plus parC; none in susceptibles), which means the mutated state co-segregates with lineages. [search-snippet] — [PMC8173869](https://pmc.ncbi.nlm.nih.gov/articles/PMC8173869)
- Genome Medicine 2026: prediction accuracy reported stable across lineages, species and sources. [search-snippet] — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.09.24.678318.full.pdf)
- Marcusson: fitness-neutral gyrA/parC mutations allow high resistance without cost, so these can persist in lineages. [fetched] — [PLoS Pathog](https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1000541)

### Inferences
- For gyrA/parC the signal is causal and strong, so "fingerprint" risk is lower than for non-causal catalogue positions; but combos like 83+87+80 are lineage-linked (e.g. ST258/ST11), so pair features can proxy lineage; check with Mash-grouped folds.
- Reference-allele pitfall (reference = resistant allele) is not documented in my sources; encode per-position "differs from susceptible wild-type consensus" using a susceptible reference rather than the assembly reference.

### Gaps
- No literature on reference-allele-is-resistant artefacts found; flagged as unverified.
