# Mechanism-typed features/edges vs coarse labels, and genome-graph structure vs no-edge controls (Klebsiella/Enterobacterales AMR)

Verification tags: [FETCHED] = page text read via WebFetch; [SNIPPET] = only a web-search summary seen (not verified at source). Many PMC/bioRxiv fetches failed (HTTP 429/403/reCAPTCHA), so several items stay snippet-only. Overlap with the earlier folder "Hướng đồ thị AMR Klebsiella" (HGAT-AMR, AMR-GNN, PanKA basics) is not repeated, except where needed.

## Q1. Does Kleborate-style typing predict MIC / S-I-R better than raw gene presence?

### Takeaway
I found no published paper that directly compares Kleborate-typed features (ESBL/carbapenemase/porin/colistin/resistance score) against raw gene presence/absence in an ML model, so the "typed beats raw" claim is unverified. What is verified: Kleborate's own typing is mechanism-level, and its authors show that MIC depends on enzyme type and porin status, but they explicitly say Kleborate reports genotype and does not predict phenotype.

### Cited Findings
- Kleborate resistance score: 0 = no ESBL/carbapenemase; 1 = ESBL without carbapenemase; 2 = carbapenemase without colistin resistance; 3 = carbapenemase plus colistin resistance. Colistin flagged by MgrB/PmrB truncation/loss or mcr; porins OmpK35/OmpK36 truncation and OmpK36 GD/TD loop insertions are typed; GyrA/ParC mutations screened. [FETCHED, first 100k chars] — [Lam et al. 2021, Nat Commun, PMC8263825](https://pmc.ncbi.nlm.nih.gov/articles/PMC8263825)
- In 9,705 non-redundant K. pneumoniae genomes: 48% ESBL, 43% carbapenemase; resistance score 1 in 22.3%, 2 in 37.1%, 3 in 5.9%. [FETCHED] — same source
- EuSCAPE: KPC and NDM were associated with mean meropenem MIC > 8 mg/L even with wild-type porins; OXA and VIM needed OmpK mutations to reach that level; porin defects important for full carbapenem resistance ("complex"). 70.2% (651/927) of carbapenem-non-susceptible isolates carried carbapenemases (so ~30% are unexplained by a carbapenemase flag). [FETCHED] — same source
- Authors state Kleborate "reports genotypes only and does not predict phenotypes" (no AUROC/accuracy vs raw genes reported). [FETCHED] — same source
- Supporting associative evidence for porin as a finer feature: in ST258 KPC isolates blaKPC copy number and some porin mutations raised carbapenem MICs, ompK37 mutations were associated with lower MICs; doripenem median MIC 128 vs 16 ug/ml for major ompK36 mutants vs wild-type/minor (P=0.002); in OXA-48 producers ompK35 changes did not correlate with high-level meropenem resistance. [SNIPPET] — [PMC8547452](https://pmc.ncbi.nlm.nih.gov/articles/PMC8547452/) (and related results listed in the same search; per-claim attribution within the snippet is uncertain)
- A 2021 mSystems study (166 isolates) reportedly found whole-genome ML gave no substantial improvement in predicting high vs low carbapenem MIC. [SNIPPET, small n] — [mSystems via DOAJ](https://doaj.org/article/785657a5d69e48f983c300f7f8e48ba9)
- A bioRxiv preprint "Improved prediction of AMR in K. pneumoniae using ML" says some studies show ML beating rule-based tools (ResFinder, AMRFinderPlus, Kleborate) for several antibiotics; I could not fetch numbers. [SNIPPET] — [bioRxiv 2024.12.10.627815](https://www.biorxiv.org/content/10.1101/2024.12.10.627815.full.pdf)
- CG258 polymyxin: gene-content features gave AUROC 0.894 vs k-mers 0.692 (P=0.015), n>600; comparator featurization not confirmed. [SNIPPET] — [PMC7253370](https://pmc.ncbi.nlm.nih.gov/articles/PMC7253370)

### Inferences
- The strongest finer-than-class evidence is mechanistic: carbapenem MIC varies within "carbapenemase present" by enzyme family (KPC/NDM vs OXA-48/VIM) and porin state, so an edge typed enzyme-family and a porin node should carry signal a "Carbapenemase" class label does not. This is consistent with, not proof of, a predictive gain.
- Validation in the user's data: porin evidence is thin there (memory: 0 porin isolates in validation), so any porin benefit may be untestable.

### Gaps
- No paper found with a head-to-head ML comparison: Kleborate-typed vs raw presence/absence vs AMRFinder Subclass, with numbers. The preprint 2024.12.10.627815 and PMC11410219 (Klebsiella ML from genomic data) could not be read.
- Second half of the Lam et al. PMC text (chars 100k-149k) not read.

## Q2. Intrinsic Klebsiella genes (blaSHV-1, LEN, OKP, oqxAB, fosA) and coarse-class mislabelling

### Takeaway
Kleborate deliberately omits intrinsic oqxAB, chromosomal fosA and ampH and does not count intrinsic SHV/LEN/OKP toward acquired AMR; a 2024 study shows SHV allele naming alone mislabels many alleles (21 to wildtype per the abstract snippet). So coarse gene-class rules (e.g., any "beta-lactam"/"ESBL" hit on blaSHV) create false positives.

### Cited Findings
- Kleborate does not report intrinsic oqxAB, chromosomal fosA, ampH ("don't confer clinical resistance in KpSC"); intrinsic SHV/LEN/OKP go to the Bla_chr column (penicillin/ampicillin resistance only) and are excluded from acquired AMR counts. [FETCHED] — [PMC8263825](https://pmc.ncbi.nlm.nih.gov/articles/PMC8263825)
- Kleborate assigns SHV alleles as ESBL, beta-lactamase-inhibitor-resistant, or intrinsic ampicillin-resistance-only. [SNIPPET + FETCHED abstract-level in search result] — same source
- Tsang et al. 2024 (Microb Genom 10(10), 10.1099/mgen.0.001294): 3,999 isolates with blaSHV and no other acquired beta-lactamase, matched phenotypes (KlebNET-GSP); 37 alleles reclassified vs NCBI Reference Gene Catalog/BLDB (21 to wildtype, 12 to ESBL, 4 to BLI-resistant); 8 alleles (SHV-27, -38, -40, -41, -42, -65, -164, -187) moved to wildtype; ESBL activity from Ambler sites 238 and 179, most omega-loop substitutions not ESBL; classification built into Kleborate v2.4.1. [SNIPPET; the full text fetch failed 429/403] — [Oxford record](https://www.ndm.ox.ac.uk/publication/2041731), [Cardiff PDF](https://orca.cardiff.ac.uk/173538/1/mgen001294.pdf), [bioRxiv](https://www.biorxiv.org/content/10.1101/2024.04.05.587953.full.pdf)
- Every K. pneumoniae genome carries a chromosomal SHV, explaining expected ampicillin resistance. [SNIPPET; ECDC training slide that lists oqxAB and fosA as chromosomal genes] — [ECDC learning](https://learning.ecdc.europa.eu/mod/resource/view.php?id=39352)

### Inferences
- A mechanism-typing layer between gene family and drug class should be: (a) SHV/LEN/OKP split into intrinsic-WT vs ESBL vs BLI-resistant by allele, (b) oqxAB/fosA/ampH chromosomal flagged non-informative. Allele-level, not family-level, nodes are needed, because SHV ESBL vs WT differ by 1-2 amino acids.

### Gaps
- No quantitative study of oqxAB or fosA presence vs MIC in Klebsiella was found (search returned none). LEN/OKP specifics not sourced beyond Kleborate's handling.
- Whether AMRFinderPlus Subclass itself mislabels intrinsic SHV was not verified from AMRFinderPlus docs.

## Q3. Genome-GNN AMR papers with pangenome, adjacency or PPI graphs: baselines and edge controls

### Takeaway
I found no genome-level AMR GNN paper (Klebsiella or other) that reports a shuffled-edge or no-edge ablation. Existing graph work either builds isolate-similarity graphs (AMR-GNN, Kmer-GNN) or is gene-level (ARG classification) rather than isolate phenotype prediction. Evidence of graphs helping over strong tabular baselines is absent in what I could verify.

### Cited Findings
- AMR-GNN (bioRxiv 2025): edges from adjacency matrices between isolates; reportedly beat elastic net and CNN baselines; no XGBoost/RF or edge ablation seen. [SNIPPET; fetch 429] — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.07.24.666581.full.pdf)
- Kmer-GNN (NSF PAR, MIC prediction): similarity graph from k-mer sequence similarity (cosine, longest common sequence), not gene order. [SNIPPET] — [NSF PAR 10574798](https://par.nsf.gov/servlets/purl/10574798)
- PANGENSA (ICLR 2026 listing): compacted de Bruijn graph topology as structural prior for finding resistance determinants in pangenomes; snippet shows no adjacency ablation. [SNIPPET] — [ICLR](https://www.iclr.cc/virtual/2026/10021616)
- PangenomeNet (BMC Bioinformatics 2021): non-GNN co-function network on E. coli pangenome clusters. [SNIPPET] — [PMC8579557](https://pmc.ncbi.nlm.nih.gov/articles/PMC8579557/)
- PPI/gene-level graph work: Bioinformatics 2024 random forest on STRING physical PPI networks of ESKAPE pathogens to classify resistance genes (not isolate phenotype); GNN-ARG predicts ARGs from protein interaction graphs; a 2026 Virginia Tech thesis reports gains from gene-neighbourhood graphs for ARG recovery. No same-data GNN-vs-RF comparison found. [SNIPPET] — [GNN-ARG, LSU](https://repository.lsu.edu/enviro_sciences_pubs/151), [Crossref 10.1186/s12859-024-05687-9](https://api.crossref.org/works/10.1186%2FS12859-024-05687-9)
- HGAT-AMR (M. tuberculosis): LR tied or beat the GNN on 2 of 4 drugs (see earlier note heterogeneous_graph.md). — [PMC8575050](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/)

### Inferences
- Because published work lacks edge controls, any claim that a context/PPI graph helps is unsupported by literature; the user's own result (context graph no help) is consistent with the absence of positive evidence, though absence is not proof.

### Gaps
- Sample sizes of AMR-GNN/Kmer-GNN not retrieved. No Klebsiella-specific genome GNN found. GitHub MCP was unavailable.

## Q4. Colocalization of resistance genes with mobile elements: signal beyond presence/absence

### Takeaway
Colocalization is well established as a descriptive property, but I found no study quantifying a predictive gain from adding contig/plasmid neighbour features over presence/absence.

### Cited Findings
- Review: genomic context of an AMR gene is often argued to matter more than gene identity/quantity; a "mobility index" = contigs with both AMR gene type and MGE gene / contigs with that AMR gene type. [SNIPPET] — [PMC7338343](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7338343/)
- Enterococcus pan-genome ML (Nat Commun 2023): MGE-only features alone yielded highly accurate predictions, attributed to association with key resistance genes; the authors note allelic variation/regulatory mutations are missing from presence/absence profiles. [SNIPPET] — [s41467-023-43549-9](https://www.nature.com/articles/s41467-023-43549-9.pdf)
- 27,155-genome study labelled AMR contigs plasmid vs chromosomal (PlasFlow); more widespread genes more plasmid-encoded. [SNIPPET] — see Nature Commun listing above (attribution unclear)

### Inferences
- The Enterococcus finding is a warning: MGE features predict because they proxy for the resistance genes, so MGE adjacency may add no signal once the gene is present (consistent with user's memory: acquired genes 84% MGE-adjacent, but adjacency is nearly deterministic per gene).

### Gaps
- No direct ablation (gene presence vs gene+MGE-neighbour) in Enterobacterales found.
