Reference **T1mge_noedges**. Negative difference = config better. Folds = Mash folds; seeds averaged inside a fold.

| Config | Runs | macro NLL | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | − ref | Folds better | 95% bootstrap | P(better) | VME | ME |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T1mge_noedges | 15 | 0.675 | 0.661 | 0.813 | 0.524 | 0.676 | 0.699 |  |  |  |  | 6.5% | 9.3% |
| T1mge_real | 15 | 0.662 | 0.642 | 0.767 | 0.528 | 0.671 | 0.703 | -0.012 | 3/5 | [-0.019, -0.006] | 1.00 | 5.7% | 8.1% |

**Per drug group** (config − ref, mean per-drug NLL difference over folds) and VME gate (total ≤ +1 pp, group ≤ +3 pp):

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin | ΔVME total (pp) | Groups VME > +3 pp |
|---|---|---|---|---|---|---|---|---|---|
| T1mge_real | -0.021 | -0.017 | -0.008 | -0.002 | +0.004 | -0.045 | +0.014 | -0.8 | amikacin |

**VME / ME by drug group (%):**

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin |
|---|---|---|---|---|---|---|---|
| T1mge_noedges | 18.8 / 8.0 | 4.6 / 18.6 | 6.5 / 4.6 | 1.6 / 19.8 | 4.6 / 10.8 | 28.2 / 0.2 | 0.3 / 27.8 |
| T1mge_real | 15.6 / 6.7 | 3.8 / 17.1 | 7.1 / 4.6 | 1.7 / 13.1 | 4.6 / 10.1 | 32.6 / 0.0 | 0.1 / 25.0 |
