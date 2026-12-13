Reference **hyb_T1_noedges**. Negative difference = config better. Folds = Mash folds; seeds averaged inside a fold.

| Config | Runs | macro NLL | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | − ref | Folds better | 95% bootstrap | P(better) | VME | ME |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hyb_T1_noedges | 15 | 0.677 | 0.665 | 0.806 | 0.542 | 0.662 | 0.708 |  |  |  |  | 6.0% | 10.9% |
| hyb_T1_real | 15 | 0.671 | 0.662 | 0.814 | 0.538 | 0.635 | 0.703 | -0.006 | 4/5 | [-0.015, +0.003] | 0.90 | 6.6% | 9.7% |

**Per drug group** (config − ref, mean per-drug NLL difference over folds) and VME gate (total ≤ +1 pp, group ≤ +3 pp):

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin | ΔVME total (pp) | Groups VME > +3 pp |
|---|---|---|---|---|---|---|---|---|---|
| hyb_T1_real | -0.015 | +0.003 | -0.023 | +0.004 | -0.031 | +0.006 | +0.012 | +0.6 | none |

**VME / ME by drug group (%):**

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin |
|---|---|---|---|---|---|---|---|
| hyb_T1_noedges | 14.8 / 10.0 | 3.7 / 20.9 | 8.2 / 4.4 | 2.0 / 24.2 | 5.8 / 13.8 | 51.6 / 0.8 | 0.4 / 44.4 |
| hyb_T1_real | 15.9 / 8.2 | 4.3 / 20.2 | 9.0 / 4.5 | 2.5 / 20.2 | 6.2 / 9.1 | 49.8 / 0.8 | 0.7 / 51.4 |
