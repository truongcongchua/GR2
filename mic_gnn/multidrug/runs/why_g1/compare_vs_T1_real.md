Reference **T1_real**. Negative difference = config better. Folds = Mash folds; seeds averaged inside a fold.

| Config | Runs | macro NLL | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | − ref | Folds better | 95% bootstrap | P(better) | VME | ME |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T1_real | 15 | 0.657 | 0.645 | 0.769 | 0.516 | 0.653 | 0.699 |  |  |  |  | 5.7% | 8.3% |
| hyb_T1_real | 15 | 0.671 | 0.662 | 0.814 | 0.538 | 0.635 | 0.703 | +0.014 | 1/5 | [+0.003, +0.024] | 0.01 | 6.6% | 9.7% |
| T1mge_real | 15 | 0.662 | 0.642 | 0.767 | 0.528 | 0.671 | 0.703 | +0.006 | 2/5 | [-0.006, +0.016] | 0.16 | 5.7% | 8.1% |
| hyb_T1mge_real | 15 | 0.696 | 0.696 | 0.836 | 0.541 | 0.657 | 0.752 | +0.040 | 0/5 | [+0.027, +0.051] | 0.00 | 8.0% | 10.7% |

**Per drug group** (config − ref, mean per-drug NLL difference over folds) and VME gate (total ≤ +1 pp, group ≤ +3 pp):

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin | ΔVME total (pp) | Groups VME > +3 pp |
|---|---|---|---|---|---|---|---|---|---|
| hyb_T1_real | +0.031 | -0.001 | -0.005 | +0.022 | +0.020 | +0.045 | +0.022 | +0.9 | aminoglycoside/tet/SXT, amikacin |
| T1mge_real | +0.078 | -0.025 | -0.022 | +0.014 | -0.003 | -0.009 | -0.005 | -0.0 | none |
| hyb_T1mge_real | +0.149 | -0.002 | +0.024 | +0.005 | +0.074 | +0.006 | -0.006 | +2.3 | aminoglycoside/tet/SXT, quinolone, amikacin |

**VME / ME by drug group (%):**

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin |
|---|---|---|---|---|---|---|---|
| T1_real | 12.7 / 7.8 | 4.4 / 16.0 | 8.1 / 4.6 | 2.1 / 14.3 | 4.5 / 11.1 | 44.7 / 0.0 | 0.5 / 26.4 |
| hyb_T1_real | 15.9 / 8.2 | 4.3 / 20.2 | 9.0 / 4.5 | 2.5 / 20.2 | 6.2 / 9.1 | 49.8 / 0.8 | 0.7 / 51.4 |
| T1mge_real | 15.6 / 6.7 | 3.8 / 17.1 | 7.1 / 4.6 | 1.7 / 13.1 | 4.6 / 10.1 | 32.6 / 0.0 | 0.1 / 25.0 |
| hyb_T1mge_real | 23.5 / 10.0 | 4.2 / 21.3 | 9.8 / 4.1 | 1.3 / 19.1 | 8.1 / 13.8 | 67.4 / 0.2 | 0.3 / 76.4 |
