# Heterogeneous / knowledge-graph GNNs for AMR and related genotype-phenotype / drug-response prediction

## Q1. AMR papers using GNNs on KGs / gene-drug / interaction graphs: did they beat strong non-graph baselines?

### Takeaway
I found no AMR paper using a typed gene -> mechanism -> drug-class -> drug graph with drug nodes receiving messages. The closest verified work is HGAT-AMR (M. tuberculosis, isolate-SNP heterogeneous graph, 13,402 isolates). It beat baselines on only 2 of 4 drugs; logistic regression won the other two. No XGBoost comparison in that paper.

### Cited Findings
- HGAT-AMR graph: undirected, isolate nodes plus SNP nodes, 24 node types (isolates + 23 per-gene SNP types), isolate-SNP edges only, 2-layer heterogeneous graph attention (type-level + node-level). Not a drug/mechanism KG; drugs are separate tasks, not nodes. — [PMC8575050](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/)
- Data: 13,402 isolates, up to 11 drugs; 4 first-line drugs analysed (INH 8,754; RIF 8,246; EMB 12,073; PZA 4,107 tested); only 3,574 isolates have all four. Baselines: direct association, logistic regression, SVM, multi-label random forest. No XGBoost or DNN. — [PMC8575050](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/)
- AUROC: INH 98.53 (HGAT) vs LR 98.51 (near tie); RIF 99.10 (HGAT); EMB best LR 96.68 vs HGAT 96.50; PZA best LR 93.70 vs HGAT 92.90. For RIF, direct association and classic ML beat the GNN on sensitivity/specificity/F1 (authors attribute to rpoB being the dominant gene). — [PMC8575050](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/)
- Reported limitations: inductive (unseen-node) setting degraded performance in some settings; full-adjacency training is costly; evaluation pooled train+test nodes, and embedding initialisation used the full dataset (possible leakage for unseen nodes). — [PMC8575050](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/)
- AMR-GNN (bioRxiv 2025, multi-representation GNN, Pseudomonas antipseudomonal agents): search snippet says it outperformed baselines including elastic net and CNN. I could not fetch the full text (HTTP 429), so graph design, XGBoost comparison and sample sizes are UNVERIFIED. — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.07.24.666581.full.pdf)
- Other adjacent items seen only as search snippets (UNVERIFIED details): GCN on PncA variants for pyrazinamide (BMC Microbiology 2026, authors call it proof of concept on a small dataset); Kmer-GNN for MIC; PANGENSA (ICLR 2026, graph-constrained ML on de Bruijn graphs). — [Search result: PMC8575050 family](https://pmc.ncbi.nlm.nih.gov/articles/PMC8575050/) (no direct page fetched for these)
- Non-graph pangenome baseline relevant to Klebsiella: PanKA uses gene presence/absence plus other features for E. coli and K. pneumoniae over 20 antibiotics (not a GNN) — [PMC11369404](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11369404/) (details from snippet only).

### Inferences
- Even in the best-matched AMR heterogeneous-GNN paper, LR is competitive or better on single-gene-dominated drugs; this fits the expectation that a graph adds little when presence/absence of a few known genes already explains the phenotype.
- Nothing found tests drug nodes receiving messages in AMR; this design is untested in the literature I could reach.

### Gaps
- No verified AMR paper with gene->mechanism->class->drug typed KG. No verified XGBoost-vs-GNN head-to-head in AMR. AMR-GNN, Kmer-GNN, PncA GCN, PANGENSA full texts not read. GitHub MCP unavailable; searches limited to ~15 calls, so coverage is not exhaustive.

## Q2. Overfitting of heterogeneous GNNs with relation-specific parameters on small data; parameter-sharing remedies

### Takeaway
The R-GCN authors themselves flag parameter growth per relation as an overfitting risk on rare relations and propose basis/block-diagonal sharing. A later paper argues learned relation weights matter little (random weights compete). I found no small-data AMR-specific measurement.

### Cited Findings
- R-GCN: parameter count grows rapidly with number of relations, which "can easily lead to overfitting on rare relations"; remedies are basis decomposition (shared bases, relation-specific coefficients) and block-diagonal decomposition. — [arXiv 1703.06103](https://arxiv.org/pdf/1703.06103)
- "R-GCN: The R Could Stand for Random" (Degraeve et al., 2022): random, untrained RR-GCN can compete with fully trained R-GCN on node classification and link prediction; authors conclude the message-passing paradigm, not learned weights, is the main contribution. (Abstract only; no numbers.) — [arXiv 2203.02424](https://arxiv.org/abs/2203.02424)
- HGT shares parameters through node- and edge-type-dependent attention, but its reported gains (9-21%) come from the Open Academic Graph with 179M nodes, not small data. — [arXiv 2003.01332](https://arxiv.org/pdf/2003.01332)

### Inferences
- With ~1,000 isolates and 20 drugs, a per-relation weight set for rare relation types is a plausible overfitting source; basis sharing or fixed/random edge transforms are reasonable controls to include as ablations.

### Gaps
- No verified study quantifying relation-specific overfitting at ~1k samples in biology. No verified HGT-vs-simple-baseline result on small biomedical data.

## Q3. Related domains (cancer drug response, drug-target KGs, KGAT) and cold-start

### Takeaway
Evidence is mixed. A 2025 critical review finds drug-response models, including molecular-graph GNNs, learn little beyond simple baselines on GDSC/DepMap; TxGNN shows a KG-GNN winning in zero-shot disease settings. KGAT is a recommender result, not evidence for biology.

### Cited Findings
- Tran and Klau (Pattern Recognition Letters 199, 2026, doi 10.1016/j.patrec.2025.10.016): baseline tests suggest little to no meaningful biological or chemical information is learned from multi-omics or molecular graphs on GDSC and DepMap; GDSC2 replicate IC50 Pearson r only 0.563 +/- 0.230 (AUC 0.468 +/- 0.358), i.e. noisy labels cap gains. — [Duesseldorf repository PDF](https://docserv.uni-duesseldorf.de/servlets/DerivateServlet/Derivate-78009)
- Search snippet from the same document (not seen in my text extraction of first pages): even TGSA, the best method, did not surpass a simple multi-output MLP. Treat as partially verified. — [same PDF](https://docserv.uni-duesseldorf.de/servlets/DerivateServlet/Derivate-78009)
- TxGNN (Nature Medicine 2024): KG with 17,080 diseases and 7,957 drugs; zero-shot setting on diseases with no approved drugs; reported +49.2% (indications) and +35.1% (contraindications) vs eight baselines. Baseline names not verified. — [PMC11326339](https://pmc.ncbi.nlm.nih.gov/articles/PMC11326339)
- KGAT: attentive propagation over a collaborative knowledge graph (users, items, attributes); outperforms NFM and RippleNet on three benchmarks. — [arXiv 1905.07854](https://arxiv.org/abs/1905.07854)
- A 2026 preprint (snippet only) reports that small KG-embedding models (~0.8M params) predict drug behavior from targets and network topology as well as a 3.4M-param structure GNN. — [arXiv 2603.01537](https://arxiv.org/pdf/2603.01537) (UNVERIFIED beyond snippet)
- Claim that GNNs struggle in cold-start comes from a bioRxiv preprint's introduction (secondary). — [bioRxiv 2026.01.12.699148](https://www.biorxiv.org/content/10.64898/2026.01.12.699148.full.pdf)

### Inferences
- Large curated KGs with many entities (TxGNN) differ from a ~50-node mechanism hierarchy; TxGNN's success does not transfer directly. The cancer-drug-response critique suggests graph models should be compared to a strong MLP/set baseline with identical features.

### Gaps
- No verified cold-start result showing graph helps unseen bacterial strains. KGAT cold-start-specific numbers not extracted. TxGNN baseline list not retrieved.

## Q4. Verified citations

### Takeaway
All three confirmed against arXiv/publisher listings.

### Cited Findings
- R-GCN: Schlichtkrull, Kipf, Bloem, van den Berg, Titov, Welling. "Modeling Relational Data with Graph Convolutional Networks." arXiv 1703.06103 (v1 17 Mar 2017, v4 26 Oct 2017); ESWC 2018 (Springer LNCS, doi 10.1007/978-3-319-93417-4_38). — [arXiv](https://arxiv.org/pdf/1703.06103), [Springer](https://link.springer.com/doi/10.1007/978-3-319-93417-4_38)
- HGT: Ziniu Hu, Yuxiao Dong, Kuansan Wang, Yizhou Sun. "Heterogeneous Graph Transformer." arXiv 2003.01332; The Web Conference (WWW) 2020, Taipei. — [arXiv](https://arxiv.org/pdf/2003.01332)
- KGAT: Xiang Wang, Xiangnan He, Yixin Cao, Meng Liu, Tat-Seng Chua. "KGAT: Knowledge Graph Attention Network for Recommendation." KDD 2019, doi 10.1145/3292500.3330989; arXiv 1905.07854. — [arXiv](https://arxiv.org/abs/1905.07854), [SMU](https://ink.library.smu.edu.sg/sis_research/7287)

### Inferences
- None.

### Gaps
- Page numbers for the proceedings versions not checked.
