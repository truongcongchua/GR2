# Population / sample-similarity graphs (node = isolate) with query-dependent neighbours: generalization to unseen groups or lineages

Scope note: this file adds to /media/data3/users/luongdth/KLEBSIELLA/research_notes/Hướng đồ thị AMR Klebsiella/retrieval_lineage.md and does not repeat it. That file already covers TabR Appendix B, ModernNCA SNS, RETRO leakage, Brinda 2020 numbers, Lüftinger, Fistarol, Yu et al., DomainBed, Group DRO and TableShift's ID/OOD trade-off. Verification tags: [FETCHED] = abstract or page read through WebFetch; [SNIPPET] = search-result summary only.

## 1. Population graphs / patient-similarity GNNs on unseen sites or groups: generalize or leak?

### Takeaway
The population-graph literature (Parisot, Cosmo/Kazi) mostly reports in-distribution or single-split numbers. I found no paper that masks the query's own site or group from the neighbour pool during training. The few critical sources say that graph-based models often do not beat graph-agnostic baselines, that single-split ABIDE numbers do not demonstrate unseen-site generalization, and that the transductive graph does not simply accommodate new nodes. Cosmo et al. claim an inductive model, but the abstract gives no unseen-group test.

### Cited Findings
- Cosmo et al., "Latent-Graph Learning for Disease Prediction" (MICCAI 2020) learns one population graph end-to-end with the classifier; an MLP embeds the node features and a learnable soft threshold prunes edges, so neighbours are query-dependent and learned. The abstract calls the GCN "spatial and inductive" (can predict for unseen patients) and gives no figures or unseen-site test. [FETCHED] — [arXiv 2003.13620](https://arxiv.org/abs/2003.13620)
- The same paper reportedly beats Multi-GCN, InceptionGCN and DGM on TADPOLE and on UK Biobank age prediction. This comes from a third-party review summary, not the paper. [SNIPPET] — [search summary via arXiv 2003.13620 listing](https://arxiv.org/pdf/2003.13620)
- Differentiable Graph Module (DGM, Kazi et al.) is the same group's more general latent-graph learner. Only the title and abstract were seen. [SNIPPET] — [arXiv 2002.04999](https://arxiv.org/pdf/2002.04999)
- OTGCN ("Population Graph Cross-Network Node Classification for Autism Detection Across Sample Groups") treats ABIDE collection sites as source and target networks and uses optimal transport to correct the domain drift between sites; the abstract has no metrics. This confirms that site shift is a recognized problem for population graphs, but I have no numbers. [FETCHED abstract] — [arXiv 2401.05478](https://arxiv.org/abs/2401.05478)
- A 2026 ABIDE study reports that a 95.0% accuracy for a graph-attention ensemble comes "from a single site-stratified test split of 60 subjects" and does not show generalization to unseen sites. On the 1,035-subject analysis BrainGAT reaches 58.26% mean accuracy, below an SVM at 69.37%. Typical multi-site ABIDE benchmarks are about 65-70%. Accuracy on 60 test subjects moves 1.67 points per prediction. This is brain-graph rather than population-graph work, but it is a verified negative result on how fragile reported ABIDE numbers are. [FETCHED abstract] — [arXiv 2603.02518](https://arxiv.org/abs/2603.02518)
- A 2026 review states that a fixed-similarity-graph model "does not straightforwardly accommodate a new patient who was absent when the graph was built", that graph assumptions deserve scrutiny, and (citing other work) that baselines perform on par with graph models on several population-graph datasets. [SNIPPET, secondary review] — [arXiv 2606.27202](https://arxiv.org/pdf/2606.27202)
- Leakage in neuroimaging prediction: a Nature Communications study found that feature selection leakage and repeated subjects drastically inflate performance, while other leakage forms matter little. Repeated subjects are the analogue of near-identical isolates of one clone on both sides of a split. [SNIPPET] — [Nat Commun s41467-024-46150-w](https://link.springer.com/10.1038/s41467-024-46150-w)
- A search summary says that a heterogeneous-graph paper reports population-graph methods generally beating brain-graph methods in leave-one-site-out ABIDE-I and ADHD-200. This is a positive claim from a snippet that I did not check. [SNIPPET] — [arXiv 2502.20769](https://arxiv.org/pdf/2502.20769)
- A Springer paper splits fMRI features into site-invariant and site-specific parts, builds the population-graph edges from the site-specific part, and runs message passing on the site-invariant embeddings. I did not verify its numbers. [SNIPPET] — [Springer 978-981-99-1645-0_55](https://link.springer.com/content/pdf/10.1007/978-981-99-1645-0_55.pdf)

### Inferences
- No verified population-graph paper uses the query's-own-group masking idea. For isolates, leave-lineage-out neighbour pools would be a new design and not a replication.
- The "separate the group-specific signal (used for the edges) from the group-invariant signal (used for the node state)" design in the Springer snippet is the closest published analogue to using lineage for neighbour choice while keeping the predictor lineage-free. Its evidence is snippet-level only.
- A fixed transductive graph needs the test isolate's neighbours at inference. For a deployed AMR predictor the pool at test time lacks the lineage, which is the case that has to be simulated in training.

### Gaps
- Did not retrieve the Parisot 2018 MedIA numbers on leave-site-out, EV-GCN (arXiv 2009.02759) results, or any numbers for OTGCN.
- No paper found that quantifies leakage specifically in population-graph GCNs through group-overlapping neighbours.

## 2. AMR / bacterial phenotype predictors with neighbour or similarity logic, and what happens with no close relative

### Takeaway
Beyond Brinda 2020, the one extra verified data point is the E. coli study comparing nearest-neighbour with lineage averages: the nearest neighbour was not uniformly better, and was weakest where resistance is lineage-poor. No source gave a number stratified by distance to the nearest training relative.

### Cited Findings
- Study of three clinical E. coli databases (AAC 2020) comparing a best-genetic-match reference (nearest neighbour by Mash) with lineage-based predictors (ST averages, parametric ST/cluster logistic regression). AUC range on validation data set 2: [FETCHED]
  - Ciprofloxacin: nearest neighbour 0.83-0.92; ST reference 0.85-0.95; ST parametric 0.89-0.91.
  - Ceftriaxone: nearest neighbour 0.58-0.72; ST reference 0.67-0.85; ST parametric 0.77-0.80.
  - Gentamicin: nearest neighbour 0.65-0.66; ST reference 0.73-0.83.
  - Trimethoprim-sulfamethoxazole: nearest neighbour 0.53-0.63; ST reference 0.56-0.80.
  - Restricting to the top 25th percentile of matches raised the nearest neighbour to 0.85-0.97 (ciprofloxacin) and 0.76-0.86 (gentamicin). The ranges overlap, so the advantage is not clear-cut. — [PMC7179619](https://pmc.ncbi.nlm.nih.gov/articles/PMC7179619)
- Same study: a top-match approach with a Mash distance threshold leaves a significant number of samples without a prediction; the ST reference cannot predict for STs absent from the database (a small share that shrank as the database grew); performance plateaued at around 200 reference samples (100-200 optimal), and more diverse populations likely need larger databases. [FETCHED] — [PMC7179619](https://pmc.ncbi.nlm.nih.gov/articles/PMC7179619)
- RASE in urine metagenomics (Carroll, Brinda, Hanage et al., Microbiology Spectrum 2025) built E. coli and Klebsiella databases; MLST predictions were concordant for 73% of samples when optimized by lineage score. [SNIPPET, from the search summary] — [AGRIS record](https://agris.fao.org/search/fr/records/6798b4b1d6a63682f044d497)
- Cross-species and phylogeny-as-confounder framing: a 2026 arXiv thesis casts cross-species AMR prediction as covariate shift, and a tuberculosis paper proposes a phylogeny-related feature score to find features correlated with population structure. [SNIPPET] — [arXiv 2603.11141](https://arxiv.org/abs/2603.11141); [PMC10731705](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10731705/)

### Inferences
- Where resistance is carried by a mobile gene (cephalosporin, aminoglycoside, trimethoprim-sulfamethoxazole), lineage similarity is a poor proxy. The E. coli ranges are consistent with the pattern in this project, where neighbour information helps β-lactam yet hurts aminoglycoside. This is an analogy and not a verified result for Klebsiella.
- A model that falls back to a gene-based predictor when no near neighbour exists matches the "top 25% of matches" gain pattern: reliance on neighbour output should be gated on match distance.

### Gaps
- No source gives performance as a function of distance to the nearest training relative (the exact "no close relative" curve); no Klebsiella data.
- Did not open Brinda's own sections on lineage-score thresholds again (already in retrieval_lineage.md).

## 3. Retrieval-augmented tabular models under group/temporal shift

### Takeaway
The best verified evidence is negative: under temporal shift (TabReD), retrieval-based models (TabR, ModernNCA) lose their random-split gains, and the key fix reported is aligning training retrieval and validation with the deployment-time situation (zero training lag), which is the same principle as lineage masking. No evidence found for TabR/ModernNCA on TableShift or WILDS-tabular, nor any group-masked retrieval training.

### Cited Findings
- Cai and Ye, "Understanding the Limits of Deep Tabular Methods with Temporal Shift": in a reproduction of TabReD, retrieval-based methods "significantly decline" under temporal splits and fall behind tree-based models and MLP-PLR (TabM best), while under random split they gain the most and the rankings look i.i.d.-like. [FETCHED, first 100k of 124k characters] — [arXiv 2502.20260](https://arxiv.org/html/2502.20260v2)
- Same paper, Table 1 (average improvement relative to the MLP on the original temporal split): random split TabR +2.00%, ModernNCA +2.53%; proposed temporal split TabR +2.20%, ModernNCA +2.49%. Std dev change under random split: TabR +224%, ModernNCA +74.9%. Ranks under random vs proposed split: TabR 8.000 vs 8.125; ModernNCA 4.750 vs 4.875. [FETCHED] — [arXiv 2502.20260](https://arxiv.org/html/2502.20260v2)
- Same paper, training-lag experiment: ModernNCA gains the most from removing lag (+2.19%), which the authors read as showing that "no-lag candidates matter" for retrieval-based methods. Their protocol is a zero-lag temporal split with validation aligned to the test interval, plus a Fourier timestamp embedding. [FETCHED] — [arXiv 2502.20260](https://arxiv.org/html/2502.20260v2)
- Original TabReD average ranks under temporal splits: TabR 7.375, ModernNCA 6.500, TabM 3.125, XGBoost 3.375; TabReD's headline claim is that most new architectures gain nothing on its datasets while MLP-with-embeddings and GBDT lead. [SNIPPET] — [arXiv 2406.19380](https://arxiv.org/abs/2406.19380)
- TableShift (15 tasks): a linear trend between ID and OOD accuracy; domain-robustness methods shrink gaps but reduce ID accuracy. Already in the earlier notes; no TabR/ModernNCA result appeared in the search, so none is reported here. [FETCHED earlier, search re-confirmed] — [arXiv 2312.07577](https://arxiv.org/abs/2312.07577)
- A December 2025 paper argues TabR-style retrieval lacks mechanisms for evolving temporal dependencies. [SNIPPET] — [arXiv 2512.03678](https://arxiv.org/html/2512.03678v1)

### Inferences
- The temporal-lag result is the nearest verified analogy to lineage masking: when the candidate pool contains items that will not exist at deployment (recent past, or same-lineage relatives), retrieval models look better than they are. The ModernNCA lag gain shows retrieval is sensitive to pool composition.
- Whether a zero-lag-style fix (matching training pool to deployment pool) also repairs retrieval models under lineage shift is untested, so treat it as a hypothesis for experiment.

### Gaps
- No paper found with group-masked retrieval during training for TabR/ModernNCA, or WILDS-tabular results for them.
- Tables for TabR/ModernNCA on the original temporal split were not read directly; the ranks above are from a search summary.

## 4. Distillation of a retrieval bank into a parametric model

### Takeaway
Retrieval-to-parametric distillation retains (and sometimes exceeds) the retrieval gain in NLP in-distribution/domain-adaptation settings, per the authors' own results. I found no evidence on whether the distilled model keeps gains under group shift, and the teacher's retrieval is not masked by group in any of these.

### Cited Findings
- kNN-KD (Nearest Neighbor Knowledge Distillation for NMT) moves the kNN search to preprocessing and trains the base NMT model to learn the retrieved neighbour distribution; it keeps standard NMT training and decoding speed. Average BLEU over Koran/Medical/Law: base NMT 33.96, kNN-MT 45.19, kNN-KD 47.75 (Koran 24.86 vs 19.45; Medical 56.50 vs 54.35; Law 61.89 vs 61.78). The paper claims consistent improvement over vanilla kNN-MT, so the student exceeded the retrieval teacher in this setting. [FETCHED] — [arXiv 2205.00479](https://arxiv.org/abs/2205.00479); numbers from [ar5iv](https://ar5iv.labs.arxiv.org/html/2205.00479)
- MLP Memory: a parametric MLP pretrained to imitate a kNN retriever, interpolated with the decoder's probabilities; the abstract claims 12.3% relative improvement on five QA benchmarks, 2.5x faster inference than RAG, and up to 10 points fewer hallucinations on HaluEval. The page does not measure the share of the retriever's performance retained, and states no limitations. Authors' own claims. [FETCHED abstract] — [arXiv 2508.01832](https://arxiv.org/abs/2508.01832)
- Memory Decoder: a small decoder pretrained to imitate a non-parametric retriever; reduces perplexity by 6.17 points on average when adapting Qwen/Llama models to biomedicine, finance and law; works for models sharing a tokenizer. Authors' own claim; no retrieval-baseline comparison on the abstract page. [FETCHED abstract] — [arXiv 2508.09874](https://arxiv.org/abs/2508.09874)
- PP-KD (AACL 2022) distils into a kNN-LM student but keeps the datastore, so it is not fully parametric. [SNIPPET] — [ACL Anthology 2022.aacl-short.57](https://preview.aclanthology.org/fix_video/2022.aacl-short.57.pdf)
- "Why do nearest neighbor language models work?" reports that kNN-LM reduces perplexity even when retrieving from the same training set, so the gain is not only extra data. [SNIPPET] — [arXiv 2301.02828](https://arxiv.org/pdf/2301.02828)

### Inferences
- The student can beat the teacher (kNN-KD), so a plausible reading is that the soft neighbour distribution acts as a label smoother and regularizer. Whether that transfers to unseen lineages depends on whether the teacher's neighbours were group-masked; none of the sources test this.
- For the AMR case, distilling a lineage-masked bank would give a gene-only student that has absorbed neighbour label statistics without any inference-time pool. This is a design suggestion, unverified.

### Gaps
- No evidence on distillation retaining gains under group, domain or temporal shift. No tabular or genomic retrieval distillation paper found.
- Born-again networks were not searched.

## 5. Episodic group-wise training and adversarial lineage removal

### Takeaway
Episodic leave-domain-out meta-learning exists (MLDG) and gradient-reversal removal of ancestry exists in human genomics, but I found neither applied to bacterial lineage nor combined with retrieval. The evidence on gradient reversal is thin and partly disputed.

### Cited Findings
- MLDG (Li et al. 2018): a MAML-style meta-optimization over source domains asking that steps improving the meta-train domains also improve a held-out meta-test domain; it is zero-shot transfer to new domains. Original tables were not retrieved. [SNIPPET] — [arXiv 1710.03463](https://arxiv.org/abs/1710.03463)
- DomainBed (already in the earlier notes) found a carefully tuned ERM matching DG methods. The earlier note's source should be used for any MLDG-versus-ERM comparison. — [arXiv 2007.01434](https://arxiv.org/abs/2007.01434)
- Zhao and Wang (2022, IEEE workshop) use an adversarial framework to learn phenotype-relevant features while removing population information from the latent representation; their reported correlation of 74.17% beats random forest and dual-CNN baselines in the summary table. [SNIPPET] — [project page](https://wenlu-w.github.io/project/2022/12/01/ai4genomics.html)
- A 2024 medRxiv preprint on type 2 diabetes uses gradient reversal to unlearn ancestry. [SNIPPET] — [medRxiv 2024.09.12.24313579](https://medrxiv.org/content/10.1101/2024.09.12.24313579.full.pdf)
- A DisPred paper argues adversarial learning is hard to train and needs heavy tuning and uses an explicit autoencoder disentanglement instead; a 2026 preprint (not peer-reviewed) claims latent dimensionality controls ancestry leakage more than the gradient-reversal coefficient. [SNIPPET] — [PMC10517023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10517023); [Sciety 2026.04.24.720752](https://sciety.org/articles/activity/10.64898/2026.04.24.720752)
- Classical bacterial GWAS handles lineage via linear mixed models (reported to work in E. coli, S. aureus, K. pneumoniae and M. tuberculosis). [SNIPPET] — [PMC10731705](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10731705/)

### Inferences
- Adversarial lineage removal is likely to conflict with a neighbour design: lineage is exactly the information the neighbour signal carries. Removing it from the node state while using it for neighbour choice (the Springer snippet's split) is a coherent combination, but untested.
- Because the earlier notes already record that no bacterial paper applies DANN or IRM to lineage, the novelty of such a step is confirmed by two searches, though absence is not proof.

### Gaps
- No bacterial-genomics adversarial lineage removal paper; no episodic group-wise training in AMR; no combination with retrieval.
- Only snippet-level support for the adversarial human-genomics papers.
