# Learned per-isolate feature-interaction graphs / attention for AMR genotype-to-phenotype

Verification legend: [FETCHED] = page opened and read; [SNIPPET] = search-result text only. No paper was found that directly tests the central claim (learned per-isolate edges beat additive/GBDT/set models on lineage-held-out AMR at n~1000). Searches were limited (~15 calls).

## 1. AMR / bacterial papers with attention or learned interactions; did they beat strong additive baselines on lineage-held-out splits?

### Takeaway
I found no verified AMR paper showing that learned interaction graphs or attention over gene sets beat additive or GBDT baselines under lineage-held-out splits. The few attention/transformer AMR papers found use random splits or lack additive/GBDT baselines. Simple models (k-mer ML, GBDT, linear SVM) repeatedly match or beat deep models on AMR.

### Cited Findings
- VAMP-Net (arXiv 2512.21786, Dec 2025): Set Attention Block transformer over permutation-invariant variant tokens for M. tuberculosis (CRyPTIC, 12,289 isolates; RIF AUC 0.969). Baselines were only MLP/CNN on chi-squared-filtered presence/absence; no linear or gradient-boosting baseline, no lineage-held-out split mentioned, and no epistasis test reported. [FETCHED, first 100k chars only] — [arXiv](https://arxiv.org/html/2512.21786v1)
- GL-HAT (bioRxiv, Dec 2025): genome-level hierarchical attention transformer, 53 antibiotics, protein sets per genome. Only the search description was seen; the fetch returned HTTP 429. Baselines and splits UNVERIFIED. [SNIPPET] — [bioRxiv](https://www.biorxiv.org/content/10.64898/2025.12.22.695895.full.pdf)
- AMR-EnsembleNet (arXiv 2509.23552): 809 isolates per antibiotic, random 80/20 stratified split. The 1D CNN was not consistently better than XGBoost/RF: cefotaxime CNN MCC 0.5647 vs XGBoost 0.6050 (RF 0.8025 accuracy vs CNN 0.7840); ciprofloxacin CNN 0.9129 vs XGBoost 0.9253; gentamicin CNN MCC 0.3984 higher than the baselines. No lineage split. [FETCHED] — [arXiv](https://arxiv.org/html/2509.23552v1)
- "Benchmarking Genomic Encodings for AMR Prediction" (2026, E. coli): k-mer ML significantly outperformed deep learning across antibiotics; one-hot 1D-CNN showed calibration failure. Random-split-style comparison. [SNIPPET] — [JCSCE](https://jcsce.vnu.edu.vn/index.php/jcsce/article/view/6980)
- Hyun et al., Nat Commun 2023: L1 linear-SVM ensembles on 27,155 genomes, 12 species, 127 species-drug cases; recovered 263 known gene-drug mappings vs 145 for Pyseer; used 5-fold CV, no phylogeny-aware split, no non-linear or deep comparison. Linear/additive models are strong. [FETCHED] — [PMC10673929](https://pmc.ncbi.nlm.nih.gov/articles/PMC10673929)
- A benchmark of AMR phenotyping software evaluates random vs phylogeny-aware vs homology-aware folds (PMC11070729); only the abstract snippet was seen (page blocked by CAPTCHA), so results are UNVERIFIED. [SNIPPET] — [PMC11070729](https://pmc.ncbi.nlm.nih.gov/articles/PMC11070729)
- A review notes rule-based methods ignore interactions between resistance mechanisms and that ML "capable of learning complex interactions" (assertion, not a test). [SNIPPET] — see search hits e.g. [PMC7694136](https://pmc.ncbi.nlm.nih.gov/articles/PMC7694136)
- Fat-data (p >> n) genotype-phenotype classifiers generally overfit. [SNIPPET] — [PMC6411721](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6411721/)
- TB heterogeneous graph attention network (Brief Bioinform 2021) mentions RIF/INH resistance co-occurrence; details not verified. [SNIPPET] — [Oxford Eng PDF](https://eng.ox.ac.uk/media/10850/2021_binb_yy.pdf)

### Inferences
- The central hypothesis is untested in the literature found; any gain would have to be demonstrated by the user's own Mash-fold CV experiments.
- Where baselines are given, GBDT/RF/linear match deep models on AMR, so a learned-graph model must be compared against these under group-held-out folds.

### Gaps
- No Klebsiella-specific attention/graph-over-genes AMR paper found. GL-HAT details and PMC11070729 results unread. TGC-ARG (PMC11241484) seen only as a title. No negative result explicitly labelled "epistasis modelling did not help" was found.

## 2. Tabular ML: when do learned interaction layers help vs overfit at small n

### Takeaway
Gorishniy et al. and Grinsztajn et al. show no universal winner and that GBDT often still wins on medium-sized tabular data; a ResNet-like baseline is strong. Neither primary source was read in full here, so small-n specifics are limited.

### Cited Findings
- Gorishniy, Rubachev, Khrulkov, Babenko, NeurIPS 2021: GBDT vs DL choice depends on data, no universal winner; a simple ResNet-like baseline beats most sophisticated DL models; FT-Transformer is the most universal DL model; GBDT still dominates some tasks. [SNIPPET, search summary] — [arXiv 2106.11959](https://arxiv.org/pdf/2106.11959)
- Grinsztajn, Oyallon, Varoquaux, NeurIPS 2022 D&B: tree-based models remain ahead on medium-sized (~10K) tabular data; NNs handle irregular target functions and uninformative features worse. [SNIPPET] — [arXiv 2207.08815](https://arxiv.org/abs/2207.08815)
- AutoInt: multi-head self-attention with residuals for feature interactions in sparse CTR data; authors note Criteo is ~30M-dimensional and >99.99% sparse; attention weights give interpretability. [SNIPPET] — [arXiv 1810.11921](https://arxiv.org/abs/1810.11921v2)
- Fi-GNN: each feature field is a node, interaction steps correspond to interaction order, edge/node weights give interpretability. [SNIPPET] — [arXiv 1910.05552](https://arxiv.org/abs/1910.05552v2)

### Inferences
- Both CTR papers evaluate on very large datasets; they provide no evidence for n~1000. The tabular benchmarks suggest at small n a GBDT or strong regularized baseline is the bar.

### Gaps
- No small-n (about 1k rows) analysis of AutoInt/Fi-GNN found; no ablation on overfitting of learned adjacency. Exact numbers from Gorishniy/Grinsztajn not fetched.

## 3. Known non-additive AMR effects (porin loss + beta-lactamase, dfrA + sul, gyrA + parC)

### Takeaway
Porin loss plus beta-lactamase shows a well-documented synergistic MIC rise in Klebsiella. Evidence for dfrA+sul and gyrA+parC being non-additive (as opposed to simply co-occurring or multiplying) was not found in verified form.

### Cited Findings
- Porin deficiency in ESBL-producing K. pneumoniae (Rome outbreak): meropenem MIC 3-8x higher than with the porin; complementation with OmpK36 reverted it. [SNIPPET] — [PMC128712](https://pmc.ncbi.nlm.nih.gov/articles/PMC128712) (identity of the specific PMC for each claim not confirmed)
- In ST258, OmpK36 alteration with KPC-2 gives 16-fold increase in meropenem MIC (secondary statement in search result). [SNIPPET] — [PMC6718652](https://pmc.ncbi.nlm.nih.gov/articles/PMC6718652) (unconfirmed which PMC carries it)
- OXA-48 K. pneumoniae with OmpK36 changes: meropenem MIC >=8 mg/L. [SNIPPET] — search result set, [PMC8532661](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532661) (unconfirmed)
- Non-carbapenemase CRKP: IS insertion in OmpK36 promoter reduced OmpK36 expression and raised meropenem MIC; scarless excision restored susceptibility. [SNIPPET] — [PMC12086927](https://pmc.ncbi.nlm.nih.gov/articles/PMC12086927)
- ACT-1 beta-lactamase: high-level carbapenem resistance required the combination of beta-lactamase, porin disruption, and PhoE downregulation. [SNIPPET] — [PMC105658](https://pmc.ncbi.nlm.nih.gov/articles/PMC105658) (unconfirmed)
- Quinolone: systematic review, E. coli median ciprofloxacin MIC fold increase 24 for single gyrA S83L to 1533 for gyrA+parC triple mutants; other mechanisms (efflux, qnr) add further 250-4000x. Interaction not classified as additive/epistatic. [SNIPPET] — [PMC11039860](https://pmc.ncbi.nlm.nih.gov/articles/PMC11039860/table/tab1)
- sul1/sul2 co-carriage common (Tunisian Enterobacteriaceae: both in 61.25% of 80 isolates; dfrA7 40%, dfrA17 33%); sul1 deletion leaves resistance if unlinked sul2 present. These are co-occurrence/redundancy findings, not MIC synergy. [SNIPPET] — [Frontiers Microbiol 2024](https://frontiersin.org/articles/10.3389/fmicb.2024.1395953/full); [JAC 2014](https://academic.oup.com/jac/article/69/4/1050/740333)

### Inferences
- Porin x beta-lactamase is the best-supported candidate for a genuine interaction (matches user's existing ME/porin findings) but its validation set has 0 porin isolates (from project memory, not a source). sul/dfr is mostly OR-like redundancy (either gene suffices), which an additive/max-pooling set model already captures. gyrA+parC is graded/cumulative on log2 MIC, closer to additive in log space.

### Gaps
- Per-claim PMC attributions above are from a multi-result search and not individually confirmed; the writer should treat the numeric fold-changes as "snippet-level". No Klebsiella-specific quantitative epistasis estimate (log-MIC interaction coefficients) found.

## 4. Verified citations

### Takeaway
Both papers are CIKM 2019 papers with DOIs reported in search results (bibliographic data from search snippets of the CIKM anthology/arXiv, not from fetched ACM pages).

### Cited Findings
- Fi-GNN: Zekun Li, Zeyu Cui, Shu Wu, Xiaoyu Zhang, Liang Wang. "Fi-GNN: Modeling Feature Interactions via Graph Neural Networks for CTR Prediction." CIKM 2019, pp. 539-548, DOI 10.1145/3357384.3357951; arXiv 1910.05552. [SNIPPET] — [arXiv](https://arxiv.org/abs/1910.05552v2); [CIKM anthology](https://ir.webis.de/anthology/2019.cikm_conference-2019.58/)
- AutoInt: Weiping Song, Chence Shi, Zhiping Xiao, Zhijian Duan, Yewen Xu, Ming Zhang, Jian Tang. "AutoInt: Automatic Feature Interaction Learning via Self-Attentive Neural Networks." CIKM 2019, pp. 1161-1170, DOI 10.1145/3357384.3357925; arXiv 1810.11921. [SNIPPET] — [arXiv](https://arxiv.org/abs/1810.11921v2); [CIKM anthology](https://ir.webis.de/anthology/2019.cikm_conference-2019.119)
- Gorishniy, Rubachev, Khrulkov, Babenko, "Revisiting Deep Learning Models for Tabular Data," NeurIPS 2021, arXiv 2106.11959. [SNIPPET] — [NeurIPS page](https://neurips.cc/virtual/2021/poster/26866)

### Inferences
- Citations are consistent across arXiv and anthology hits; low risk.

### Gaps
- ACM DL pages not fetched directly.
