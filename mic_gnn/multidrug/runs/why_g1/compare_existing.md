Reference **set_A**. Negative difference = config better. Folds = Mash folds; seeds averaged inside a fold.

| Config | Runs | macro NLL | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | − ref | Folds better | 95% bootstrap | P(better) | VME | ME |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| set_A | 15 | 0.673 | 0.663 | 0.811 | 0.506 | 0.638 | 0.749 |  |  |  |  | 7.0% | 9.6% |
| T1_real | 15 | 0.657 | 0.645 | 0.769 | 0.516 | 0.653 | 0.699 | -0.017 | 3/5 | [-0.029, -0.005] | 1.00 | 5.7% | 8.3% |
| T1_noedges | 15 | 0.665 | 0.671 | 0.782 | 0.516 | 0.644 | 0.714 | -0.008 | 2/5 | [-0.020, +0.004] | 0.91 | 5.7% | 9.0% |
| G1old_noedges | 15 | 0.682 | 0.659 | 0.823 | 0.524 | 0.626 | 0.781 | +0.009 | 2/5 | [+0.002, +0.017] | 0.00 | 6.4% | 9.1% |
| rand_T1_real | 15 | 0.798 | 0.764 | 0.991 | 0.606 | 0.747 | 0.882 | +0.125 | 0/5 | [+0.108, +0.141] | 0.00 | 13.9% | 17.3% |

**Per drug group** (config − ref, mean per-drug NLL difference over folds) and VME gate (total ≤ +1 pp, group ≤ +3 pp):

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin | ΔVME total (pp) | Groups VME > +3 pp |
|---|---|---|---|---|---|---|---|---|---|
| T1_real | -0.146 | +0.033 | +0.008 | -0.013 | -0.020 | +0.050 | +0.023 | -1.3 | amikacin |
| T1_noedges | -0.119 | +0.033 | -0.001 | -0.019 | +0.007 | +0.090 | +0.034 | -1.3 | none |
| G1old_noedges | -0.007 | +0.016 | -0.001 | +0.014 | +0.013 | -0.002 | +0.036 | -0.6 | none |
| rand_T1_real | +0.134 | +0.140 | +0.218 | +0.083 | +0.125 | +0.046 | -0.003 | +6.9 | aminoglycoside/tet/SXT, carbapenem, quinolone, amikacin |

**VME / ME by drug group (%):**

| Config | aminoglycoside/tet/SXT | cephalosporin/aztreonam | carbapenem | penicillin(+inhibitor) | quinolone | amikacin | nitrofurantoin |
|---|---|---|---|---|---|---|---|
| set_A | 23.6 / 9.5 | 3.4 / 19.8 | 9.1 / 3.7 | 1.1 / 16.8 | 5.5 / 12.7 | 38.1 / 0.0 | 0.0 / 27.8 |
| T1_real | 12.7 / 7.8 | 4.4 / 16.0 | 8.1 / 4.6 | 2.1 / 14.3 | 4.5 / 11.1 | 44.7 / 0.0 | 0.5 / 26.4 |
| T1_noedges | 14.4 / 8.7 | 3.6 / 17.7 | 7.9 / 4.6 | 2.1 / 14.0 | 6.0 / 12.3 | 32.2 / 0.1 | 0.3 / 31.9 |
| G1old_noedges | 20.8 / 7.8 | 3.6 / 19.9 | 8.8 / 4.1 | 1.1 / 16.2 | 5.7 / 12.0 | 16.8 / 0.0 | 0.1 / 22.2 |
| rand_T1_real | 32.1 / 19.5 | 6.2 / 34.4 | 74.3 / 1.7 | 1.8 / 36.3 | 10.7 / 27.0 | 61.2 / 0.0 | 0.0 / 47.2 |
