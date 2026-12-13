# Retrieval / query-dependent neighbour models and lineage-aware generalization for AMR prediction

## (a) Does retrieval/neighbour attention improve OOD-group generalization, and how to train it without leaking group identity?

### Takeaway
No source found shows that retrieval models (TabR, ModernNCA, RETRO) improve generalization to held-out groups. The TabR and ModernNCA papers report i.i.d.-style benchmark gains. TabR's own appendix warns that training-time retrieval must mimic deployment-time retrieval, and the RETRO literature shows retrieval models exploit overlap/leakage between neighbours and queries. This is the same failure mode as lineage leakage in AMR. Domain-generalization evidence (DomainBed, Group DRO, TableShift) is cautionary: simple ERM is hard to beat and robustness methods trade away in-distribution accuracy.

### Cited Findings
- TabR is an FFN with a "custom kNN-like component in the middle"; it retrieves training objects and uses their features and labels. The abstract claims best average performance among tabular DL models and beating GBDT on the "GBDT-friendly" benchmark. The abstract states no limitations and no OOD results. — [arXiv 2307.14338 (Gorishniy et al., ICLR 2024)](https://arxiv.org/abs/2307.14338)
- TabR default: the target object is excluded from its own context ("by default a target object is not included in its own context"); the candidate set is the full training set, context size m=96. — [TabR full text](https://arxiv.org/html/2307.14338)
- TabR Appendix B: "ideally, retrieval during training should simulate retrieval during deployment"; for time series it must retrieve only from the past; retrieving from "related objects" can be unfair if such objects will not exist at deployment. This is the closest verified statement to the "mask the query's own group" principle, but it is a design remark and is not tested with group-wise masking. — [TabR full text](https://arxiv.org/html/2307.14338) (I read only the first ~100k of ~164k characters)
- TabR cost caveats: more than 18 h on the full Weather dataset without "context freezing"; about 3h15 with freezing; retrieval overhead means it "may not scale to truly large datasets as-is." — [TabR full text](https://arxiv.org/html/2307.14338)
- ModernNCA ("Revisiting Nearest Neighbor for Tabular Data", ICLR 2025): a deep, SGD-trained NCA. Over 300 datasets it wins 123 / ties 108 against TabR and wins 114 / ties 81 against CatBoost. Average rank: ModernNCA 4.56, CatBoost 4.61, TabR 5.36. — [arXiv 2407.03257](https://arxiv.org/html/2407.03257)
- ModernNCA training uses stochastic neighbour sampling (SNS): each mini-batch draws a random subset of the training set (rate searched in [0.05, 0.6]) as neighbour candidates; 30-50% beat the full set. The softmax denominator excludes the query itself; the paper does not say how the query is handled within the SNS subset. — [arXiv 2407.03257](https://arxiv.org/html/2407.03257)
- ModernNCA's own stated limitations: no explicit modelling of temporal relationships (a possible problem under distribution shift), and weakness when d >> N. — [arXiv 2407.03257](https://arxiv.org/html/2407.03257)
- RETRO leakage: Borgeaud et al. removed training docs with 13-gram MinHash Jaccard >= 0.8 to val/test docs and acknowledged that retrieval models "may more easily exploit evaluation dataset leakage." — [RETRO, arXiv 2112.04426](https://arxiv.org/pdf/2112.04426), as summarised by search result only (I did not open the PDF)
- Follow-up critique (Norlund et al. 2023): part of RETRO's gains come from lexical overlap with retrieved neighbours; the model enters a "copy mode"; at n=5 overlapping tokens the loss is 6% of the non-overlapping loss. — [arXiv 2302.12128](https://arxiv.org/pdf/2302.12128) (from search snippet; full text not opened)
- Population graphs: Parisot et al. use sparse population graphs (vertices = image features, edges = phenotypic similarity), GCN trained on partially labelled graphs (transductive). Reports 69.5% accuracy on ABIDE (vs prior 66.8%) and 77% on ADNI MCI conversion. The paper I verified is the MICCAI 2017 version, "Spectral Graph Convolutions for Population-based Disease Prediction"; the 2018 MedIA journal version was not checked. — [arXiv 1703.03020](https://arxiv.org/abs/1703.03020)
- Correct and Smooth (Huang et al., ICLR 2021): a simple base predictor on node features, then two label-propagation post-processing steps (correct correlated error, smooth). It is not trained end-to-end. It is reported to match or beat GNNs on many transductive benchmarks, and on OGB-Products to exceed the best GNN with 137x fewer parameters and >100x less training time. — [arXiv 2010.13993](https://arxiv.org/abs/2010.13993v2); [search summary](https://iclr.cc/virtual/2021/poster/3274)
- DomainBed: when carefully implemented, ERM is state-of-the-art across all tested datasets, i.e. competitive with specialised DG algorithms. — [arXiv 2007.01434](https://arxiv.org/abs/2007.01434)
- Group DRO: "naively applying group DRO to overparameterized neural networks fails"; with strong L2 regularisation or early stopping, worst-group accuracy rose 10-40 points on one NLI and two image tasks. Requires predefined groups. — [arXiv 1911.08731](https://arxiv.org/abs/1911.08731)
- TableShift (tabular benchmark, 15 tasks): domain robustness methods can reduce shift gaps but at the cost of reduced ID accuracy. — [arXiv 2312.07577](https://arxiv.org/abs/2312.07577)
- IRM (Arjovsky et al.): learns a representation whose classifier is optimal across multiple training environments; claimed link to causal invariances. Abstract only; no genomics evidence. — [arXiv 1907.02893](https://arxiv.org/abs/1907.02893)

### Inferences
- For a TabR/ModernNCA-style model on isolates, the verified-by-analogy recipe is: exclude the query itself AND all isolates of the query's lineage group (Mash cluster/ST) from the candidate set during training, so training retrieval matches deployment on an unseen lineage. TabR's Appendix B supports the principle, but no source tests lineage-masked retrieval. This is my inference.
- ModernNCA's SNS (random candidate subset per batch) does not by itself prevent same-lineage near-duplicates from being retrieved; it only subsamples them.
- Because RETRO-style gains were partly due to overlap/copy behaviour, a retrieval model evaluated on random splits of clonal bacteria would likely show similar inflated gains. Inference, not shown directly.
- Correct-and-Smooth is a post-hoc label-propagation scheme; it implies that the neighbour-label signal is separable from the base model, which may make it easy to ablate (base only vs base + propagation) on lineage-held-out folds. Inference.

### Gaps
- No verified paper trains TabR/ModernNCA/neighbour attention with group-wise leave-out of the query's group, or measures OOD-group gains from retrieval. The TableShift results for TabR-type models were not checked.
- kNN-LM (Khandelwal et al.) was not searched or verified.
- The 2018 MedIA version of Parisot et al. and any critique of population graphs (e.g. leakage in transductive graph construction) were not verified.
- DANN (Ganin et al.) and adversarial lineage removal were not directly opened; the one search found no bacterial-genomics paper applying domain-adversarial training to lineage (see (b)/(c) below).
- IRM and Group DRO in genomic phenotype prediction: no evidence found.

## (b) How AMR work evaluates population structure, and how much performance drops on unseen lineages

### Takeaway
Random k-fold CV overestimates AMR performance; verified drops range from a few balanced-accuracy points (Mash distance-aware CV, ~4.5%) to very large for SNP features on held-out S. aureus clades (F1 0.84-0.94 random vs 0.56-0.64 lineage-held-out). Gene-content features degrade much less. Phylogeny-aware CV is now explicitly recommended (Yu, Wheeler, Barquist, PLOS Biol 2025, which includes K. pneumoniae).

### Cited Findings
- Lüftinger et al. (Front. Cell. Infect. Microbiol. 2021): 8,704 genomes, 5 pathogens, 77 species-compound combinations. Random CV gave average balanced accuracy 4.45% higher than distance-aware CV (folds built from Mash distances); 60/77 pairs significantly higher under random CV. On an independent P. aeruginosa set (140 samples), bACC was 10.12% below the random-CV estimate, so even distance-aware CV did not fully remove the optimism. The paper does not mention kNN. — [PMC7917081](https://pmc.ncbi.nlm.nih.gov/articles/PMC7917081) (via Europe PMC full text)
- Fistarol, Gervasio, Szollosi (npj Antimicrob. Resist. 2025), S. aureus, 4,255 isolates, 6 antibiotics, XGBoost. Macro-F1 gene copy-number vs SNP: random splits 0.925-0.988 vs 0.838-0.935; lineage-held-out scheme 1: 0.875 vs 0.557; scheme 2: 0.904 vs 0.638. Whole clades withheld. — [PMC12708672](https://pmc.ncbi.nlm.nih.gov/articles/PMC12708672) (via Europe PMC)
- Yu, Wheeler, Barquist (PLOS Biology 2025;23(12):e3003539): >24,000 genomes, 5 species (E. coli, K. pneumoniae, S. enterica, S. aureus, S. pneumoniae; 3,204-7,188 genomes per species; 27 antibiotics), LightGBM, 6,740 models. Deliberately biased training schemes confounding resistance with phylogeny gave "much lower" AUC, and more data did not fix it. Recommends phylogeny-aware (held-out-clade) CV as standard. Suggests lineage-aware algorithms, phylogenetic placement as a baseline model. Exact AUC numbers are in figures and were not retrieved. — [PMC12707637](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12707637/)
- Cross-species extreme: a k-mer baseline (Kover) had within-species performance collapse under strict species holdout (thesis, no numbers in abstract). — [arXiv 2603.11141](https://arxiv.org/abs/2603.11141)
- James et al. 2025 review/position paper states bacterial population structure creates spurious associations; standard fixes are PCs/similarity matrices as covariates, and in bacterial ML the prevailing implicit approach is cross-validation (from search snippet, not full text). — [arXiv 2502.07749](https://arxiv.org/abs/2502.07749)
- Briefings in Bioinformatics benchmark of AMR phenotyping tools compared random, phylogeny-aware and homology-aware partitioning (search snippet only). — [PMC11070729](https://pmc.ncbi.nlm.nih.gov/articles/PMC11070729)
- Counterpoint, UNVERIFIED in detail: a 2026 preprint "A systematic analysis of machine learning pipelines for robust antimicrobial resistance prediction" (nine species-antibiotic combinations) reportedly found random-split scores above phylogeny-aware-split scores in all cases; the assertion that it argues random splits are a reasonable clinical proxy came from a search summary and I could not confirm it. — [Sciety listing](https://sciety.org/articles/activity/10.64898/2026.06.28.734076)

### Inferences
- The size of the drop depends mostly on feature type: gene content/accessory features are more robust than SNPs/core genome, in the one verified head-to-head (S. aureus). For a Klebsiella gene-family graph, the relevant prior is "gene-content-based models degrade modestly".
- Mash-distance fold construction is accepted practice (Lüftinger 2021), but it does not fully remove optimism in the one external test, so an independently collected holdout is still desirable.

### Gaps
- No Klebsiella-specific numbers for lineage-held-out vs random drop were retrieved (Yu et al. include K. pneumoniae, but figures were not read, and full text beyond ~100k characters was not read).
- GWAS-style correction (LMMs, e.g. pyseer/bugwas) was not searched in this session.
- Aselstyne preprint details unverified (see above).

## (c) Are similarity/kNN-based AMR predictors accepted, and what is the lineage-vs-mechanism criticism?

### Takeaway
Genomic neighbour typing (Brinda et al., Nature Microbiology 2020) is a published, accepted similarity-based AMR predictor, but its authors state it depends on a representative database, and it relies on population structure correlating with resistance rather than on causal determinants. This is the lineage-memorisation concern, acknowledged in the method's own limitations.

### Cited Findings
- Brinda et al.: predicts phenotype from a sample's closest relatives in a reference genome database using k-mer matching; S. pneumoniae isolates with a representative database 91% sensitivity / 100% specificity, N. gonorrhoeae 81%/100%; WHO reference strains with an incomplete database 67%/91% (n=56), where most errors were attributed to missing close relatives. — [Nature Microbiology 2020 via PMC7044115](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7044115/)
- Stated limitations: database representativeness; recently emerged resistance gives low-confidence calls because resistant and susceptible strains can be genetically very similar; less suitable where resistance arises rapidly on diverse backgrounds. Premise: "population structure correlates with resistance", so no causal determinants are needed. — same source (Europe PMC full text; first ~100k characters read)
- A lineage-score threshold (0.6) and a susceptibility score (0.4-0.6 flagged low confidence) are used so the method abstains when the lineage is not confidently matched. — same source
- Fistarol et al. 2025 note that models based on curated marker panels or core-genome SNPs often fail to generalise to novel lineages (search-summary wording; abstract table confirms the SNP drop above). — [PMC12708672](https://pmc.ncbi.nlm.nih.gov/articles/PMC12708672)
- Yu et al. 2025: biased sampling tied to population structure confounds ML AMR prediction; recommends phylogenetic placement as a baseline, i.e. a lineage-only baseline is the proper comparator for any neighbour method. — [PMC12707637](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12707637/)

### Inferences
- A retrieval/neighbour model for Klebsiella should be compared against (i) a nearest-lineage/phylogenetic-placement baseline and (ii) a genes-only model on lineage-held-out folds; if the neighbour model's gain disappears there, it is memorising lineage.
- Brinda's abstain-on-unmatched-lineage logic is a ready template for a gate on retrieval confidence.

### Gaps
- No source found applying domain-adversarial training, Group DRO or IRM to bacterial lineage in AMR/genomic phenotype prediction (one search; absence is not proof).
- The 2020 E. coli nearest-neighbour vs ST-average study (PMC7179619) surfaced in a search but was not opened; its findings are unknown.
- No named critique paper that uses the phrase "memorising lineage vs mechanism" for kNN AMR predictors was found beyond the limitations above.
