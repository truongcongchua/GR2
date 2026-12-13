# Hierarchical/ontology-based and monotone-constrained models for AMR phenotype prediction

Method note: ~20 tool calls. PMC pages (PMC7871585, PMC6718652) returned reCAPTCHA to WebFetch, so claims from them are search-snippet only and marked [SNIPPET]. One search summary claimed the Yoo et al. LLM paper "uses ARO hierarchy"; the arXiv abstract page does not say so (marked below).

## (a) Does a hierarchy over resistance determinants (allele -> family -> subclass/ARO -> class) help generalization to unseen alleles/lineages?

### Takeaway
I found NO verified paper that tests an allele->family->ARO->drug-class hierarchy inside a genotype->MIC/phenotype model with held-out-allele or held-out-lineage evaluation in Klebsiella/Enterobacterales. Hierarchy evidence exists only for gene annotation (HMD-ARG, AMRFinderPlus's own tree) and is not shown to transfer to phenotype prediction. This is a literature gap, not evidence of failure.

### Cited Findings
- AMRFinderPlus itself stores AMR genes as a tree: families and alleles are nodes with parent_node_id, example bla > bla-A > bla-A_carba > blaKPC > blaKPC-2 (allele). Exact allele call only at 100% identity BLAST; otherwise it reports the parent node symbol (HMM-based higher nodes). Class/subclass fields give phenotype; if phenotype is incomplete, class is used as subclass. Some parent nodes group families lacking shared homology (no HMM). — [AMRFinderPlus database wiki](https://github.com/ncbi/amr/wiki/AMRFinderPlus-database)
- This means "back off to parent when allele unseen" is already built into the annotation tool; novelty is handled at annotation, not learned. (Fact: back-off behaviour as above; the learning implication is my inference.) — same source
- CARD 2023: ARO is the organizing principle of CARD; v3.2.4 has 6627 ontology terms, 5010 reference sequences, 1933 mutations, 5057 detection models; introduces 15-char CARD Short Names for ML use; paper title explicitly says "support for machine learning". — [Alcock et al., NAR 2023 (PMC9825576)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9825576/) [from search snippet; authors/venue from my memory, UNVERIFIED]
- HMD-ARG (Li et al., Microbiome 2021, doi 10.1186/s40168-021-01002-3): hierarchical multi-task CNN predicting ARG yes/no -> antibiotic family -> mechanism -> mobility from raw sequence, motivated by alignment methods being unable to find novel ARGs; validated by cross-fold, third-party gut-microbiome set, wet-lab. It is a gene annotator, not a phenotype predictor, not a GNN, and I could not verify its low-identity accuracy numbers. — [Springer](https://link.springer.com/10.1186/s40168-021-01002-3); [PMC7871585](https://pmc.ncbi.nlm.nih.gov/articles/PMC7871585/) [SNIPPET]
- Yoo, Sokhansanj, Brown, Rosen, "Predicting Anti-microbial Resistance using Large Language Models", arXiv 2401.00642 (Jan 2024, preprint, cs.CL): fine-tunes LMs on ARG databases, reports better drug-resistance-class prediction than nucleotide-only LM. The abstract page does NOT mention ARO hierarchy, held-out genes, or numbers; a search summary suggested ARO grouping, UNVERIFIED. — [arXiv](https://arxiv.org/abs/2401.00642)
- Qabel et al., "Structure-Aware Antibiotic Resistance Classification using GNNs", NeurIPS 2022 workshop: motivation that some ARGs have <33% sequence similarity to known ones but >90% structural similarity; sequence+predicted structure GNN. No drug-class ontology. — [NeurIPS virtual page](https://neurips.cc/virtual/2022/57994) [snippet only; numbers unverified]
- HGAT-AMR (Yang et al., Brief Bioinform 2021;22(6)): M. tuberculosis heterogeneous graph with isolate and SNP nodes, SNP nodes typed by gene (23 gene types), two-level (gene-type, SNP) attention. Does not evaluate novel genes; for INH, sensitivity dropped to 50% when known INH genes were excluded, i.e. reliance on known markers. Closest "hierarchical GNN" for AMR phenotype, but TB, not Enterobacterales, and gene->SNP, not ontology. — [OUP](https://academic.oup.com/bib/article/22/6/bbab299/6355133)
- Klebsiella-specific: Biffignandi et al., Microbial Genomics 2024;10(3):001222, MIC prediction in K. pneumoniae (4,367 genomes; cipro, gentamicin, pip-tazo, meropenem): features gene presence/absence and core SNPs with MAF>0.5% filter (rare variants dropped), RF/Elastic Net; train/test split was random 70/30, NOT lineage-aware; no prior biological knowledge incorporated. So even the benchmark Klebsiella MIC paper does not test lineage held-out or hierarchy. — [PMC10995625](https://pmc.ncbi.nlm.nih.gov/articles/PMC10995625/)
- Klebsiella "known unknowns" bioRxiv (2025.04.08.647753): per search summary, minimal ML models flag novel candidates; many novel hits can be spurious due to high dimensionality/feature correlation; results depend on annotation tool and database chosen. I could not fetch it (HTTP 429), UNVERIFIED. — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.04.08.647753.full.pdf)
- Allele rule-based classification already works without training data: SHV study of 3,999 K. pneumoniae (KlebNET-GSP) reclassified 37 SHV alleles vs NCBI Reference Gene Catalog/BLDB; Kleborate 2.4.1 classes novel bla_SHV alleles by causative mutations (wild-type/ESBL/BLI-resistant), which evolved multiple times by parallel substitutions. — [Oxford listing](https://www.ndm.ox.ac.uk/publication/2041731) [snippet]
- ARO/ontology failure mode (sparse coverage): CARD/AMRFinderPlus hierarchy covers only catalogued determinants; porin/regulator loss-of-function (ompK35/36, ramR, acrR, mgrB) is point/structural and not a gene "family node" - AMRFinderPlus reports point mutations as separate entries. This is my inference; I did not verify Klebsiella ontology coverage numbers.

### Inferences
- A hierarchy is most plausibly useful for beta-lactamase/aminoglycoside-modifying-enzyme alleles (parent node gives drug-class back-off, as AMRFinderPlus does), and useless for point mutations/porin loss where there is no family tree.
- Because AMRFinderPlus already returns parent symbols for unseen alleles, a learned model fed AMRFinderPlus output gets back-off for free; the added value of an extra learned hierarchy is unproven.
- Any claim "hierarchy improves unseen-allele generalization" in your project must be tested by an in-house split masking alleles; no published baseline exists to cite.

### Gaps
- No paper found with CARD/ARO ontology embedding (e.g. Poincare/hyperbolic or tree-GNN) + held-out allele or held-out lineage genotype->phenotype evaluation.
- Hierarchical GNN / tree-structured message-passing citations (Tree-LSTM Tai et al. 2015; hyperbolic embeddings Nickel & Kiela 2017) not searched/verified; do not cite from memory.
- CARD 2023 authorship and AMRFinderPlus paper (Feldgarden et al., Sci Rep 2021) not fetched.

## (b) Monotone constraints in AMR / biomedical genotype-phenotype

### Takeaway
No genotype->MIC or AMR study using monotone networks/lattices/isotonic constraints was found in any search. Monotone-network methodology is established outside biology; for AMR the evidence is absent (neither helps nor hurts), while biology (porin loss with enzyme, compensatory changes) supplies reasons the constraint may be violated or conditional.

### Cited Findings
- Sill, J. "Monotonic Networks", Advances in Neural Information Processing Systems 10 (NIPS 1997), pp. 661-667, MIT Press (eds Jordan, Kearns, Solla). Monotonicity enforced by functional form (min-max of linear units), universal approximation of continuous differentiable monotone functions, tested on corporate bond rating. — [NeurIPS page](https://papers.nips.cc/paper/1358-monotonic-networks) (title/author/volume/year verified; pages from search results [mlanthology](https://mlanthology.org/neurips/1997/sill1997neurips-monotonic))
- Sill & Abu-Mostafa, "Monotonicity Hints", NIPS 1996 (soft constraint via penalty term). — [Caltech PDF](https://work.caltech.edu/paper/NIPS-1996-monotonicity-hints-Paper.pdf) [existence from search; details unread]
- Gupta, Cotter, Pfeifer, Voevodski, Canini, Mangylov, Moczydlowski, van Esbroeck, "Monotonic Calibrated Interpolated Look-Up Tables", JMLR 17(109):1-47, 2016; lattice regression with linear inequality constraints, per-feature calibrators, case studies with up to 16 features. Note lattice size grows exponentially with features. — [JMLR](https://www.jmlr.org/papers/v17/15-243.html)
- Igel, "Smooth Min-Max Monotonic Networks", arXiv 2306.01147 (2023), ICML 2024 (PMLR 235): calls min-max network "seminal", states it often gets stuck in poor local optima due to zero partial derivatives; smooth variant fixes this; monotonicity said to act as regulariser and support plausible scientific models. The page text did not name Sill; Sill attribution comes from the search result snippet. — [arXiv](https://arxiv.org/abs/2306.01147)
- MIC modelling in K. pneumoniae: regression vs classification—Biffignandi 2024 found classification generally beat regression on real MICs and RF had better R2; recommends continuous MIC when many concentrations are tested. No monotone constraint used. — [PMC10995625](https://pmc.ncbi.nlm.nih.gov/articles/PMC10995625/)
- Generic monotone ordinal regression exists (arXiv 2007.01390 "Bayesian non-parametric ordinal regression under a monotonicity constraint"; arXiv 1804.08715 constrained regression for ordinal response with ordinal predictors) but not applied to genomics in what I found. — [arXiv 2007.01390](https://arxiv.org/pdf/2007.01390), [arXiv 1804.08715](https://arxiv.org/pdf/1804.08715) [titles from search only]
- Counter-evidence for "more resistance evidence => MIC non-decreasing, additive": porin changes combined with carbapenemase give synergistic/non-additive MIC increases; one Nature Communications 2019 ST258 study reports roughly 16-fold meropenem MIC rise from OmpK35/36 changes with KPC-2 [SNIPPET, number unverified] — [PMC6718652](https://pmc.ncbi.nlm.nih.gov/articles/PMC6718652). Porin alteration alone in ESBL/AmpC backgrounds mainly raises ertapenem — [PMC4844708](https://pmc.ncbi.nlm.nih.gov/articles/PMC4844708) [snippet]. OXA-48 producers with OmpK36 alterations: all 17 had meropenem MIC >=8 mg/L — [PMC8532661](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532661) [snippet]. A global analysis of >2,700 Klebsiella genomes asked whether OmpK35 loss is causal or merely correlated — [PMC7157821](https://pmc.ncbi.nlm.nih.gov/articles/PMC7157821) [snippet].

### Inferences
- Porin loss is monotone (never lowers MIC) but its marginal effect is conditional on enzyme presence: a monotone model is fine if it permits interactions (min-max/lattice do), but additive-monotone (e.g., monotone GAM/linear) would underfit. Marginal-effect-near-zero without enzyme is compatible with monotonicity.
- Monotonicity could be violated by: compensatory/fitness-cost mutations, gene-dosage artifacts, annotation errors, assay noise near breakpoints, and "presence of a susceptible allele" features coded as presence (e.g., wild-type SHV vs ESBL SHV is non-monotone in a gene-presence encoding unless alleles are split). Risk is in feature encoding, not the biology only.
- Plausible use: monotone in resistance-determinant inputs per drug (including drug-class-matched edges only); non-matched inputs should be unconstrained (e.g., aminoglycoside enzyme on beta-lactam output is irrelevant). This is design reasoning, not published.
- Lattice/min-max difficulties: exponential lattice size, local optima (Igel) — risk for ~hundreds of determinant inputs.

### Gaps
- No AMR/biomedical genotype-phenotype paper using monotone NN/lattice/isotonic found; also did not check "monotonic gradient boosting" (XGBoost monotone_constraints) in AMR, nor clinical-risk monotone model papers.
- Did not verify compensatory-mutation citations (e.g., rifampicin/rpoC, fitness cost) or porin-dependent-on-enzyme primary numbers (PMC fetch blocked).

## (c) Fraction of allele-level novelty at test time in surveillance data

### Takeaway
I found no verified, quantified figure for the fraction of test isolates carrying alleles unseen in training. Only anecdotal diversity data exist.

### Cited Findings
- Of 76 blaLEN-carrying K. variicola/K. pneumoniae-complex isolates, 26 distinct LEN genotypes including 13 novel allelic types (2025, Antibiotics) — [search snippet only, URL not captured; UNVERIFIED]
- SHV: 3,999 isolates, 37 alleles reclassified, 10 novel protein variants added to Kleborate — [Oxford listing](https://www.ndm.ox.ac.uk/publication/2041731) [snippet]
- Biffignandi 2024 filters variants with MAF<0.5%, meaning rare/novel variants are excluded from training by design in that benchmark — [PMC10995625](https://pmc.ncbi.nlm.nih.gov/articles/PMC10995625/)
- Claim (per search summary, unverified) that novel variants matter most in open pangenomes such as K. pneumoniae — [bioRxiv 2025.04.08.647753](https://www.biorxiv.org/content/10.1101/2025.04.08.647753.full.pdf)

### Inferences
- Allele novelty is probably concentrated in long-tail families (bla SHV/TEM/CTX-M/OXA, aac variants) while KPC/NDM major alleles are few; the project's own data (unseen-allele rate per fold) is the only reliable source — compute it directly in the Mash CV folds.

### Gaps
- No quantitative "% test isolates with unseen allele" located; AMRFinderPlus catalog counts not retrieved (wiki gives none).

## Source-quality caveats
- Verified by direct fetch: AMRFinderPlus wiki, Sill NIPS page, Igel arXiv, Yoo arXiv abstract, HGAT-AMR (OUP), Biffignandi (PMC10995625).
- Snippet-only: HMD-ARG details, CARD 2023, Qabel, SHV, porin papers (PMC pages blocked by reCAPTCHA), bioRxiv 2025 Klebsiella papers (429).
