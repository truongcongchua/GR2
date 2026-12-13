# Idea 9 7.4 item 1: cheap checks (train+validation isolates, no test)

## (a) Amikacin

R isolates 95, S isolates 980.

- R carrying any AMIKACIN-subclass call: 71/95 (75%); S: 308/980 (31%).
- R carrying a 16S methylase (rmt*/arm*/npmA): 0/95; S: 0/980.
- R with no call at all: 24 (a call-based rule cannot flag them).

| gene | in R | in S | share R among carriers |
|---|---:|---:|---:|
| aac(6')-Ib-cr5 | 9 | 234 | 4% |
| aac(6')-Ib | 61 | 72 | 46% |
| aph(3')-VI | 7 | 0 | 100% |
| aac(6')-Ib-cr | 1 | 2 | 33% |

## (b) bla families that mix ESBL/carbapenemase and other alleles

Family = graph node. A family is "mixed" if its members include a symbol with CEPHALOSPORIN/CARBAPENEM subclass and one without.

| family | #isolates | ESBL/carbapenem symbols (isolates) | other symbols (isolates) |
|---|---:|---|---|
| blaSHV~~~blaSHV100~~~blaSHV187 | 1148 | blaSHV-12 (186), blaSHV-5 (6), blaSHV-65 (4), blaSHV-31 (3), blaSHV-187 (3) | blaSHV-28 (601), blaSHV-11 (138), blaSHV-1 (129), blaSHV-27 (34), blaSHV-76 (10) |
| 0 | 176 | blaCTX-M-15 (71), blaSHV-12 (70), blaOXA-1 (67), blaOXA-48 (3), blaOXA-24 (1) | blaTEM-1 (72), blaSHV-11 (40), blaSCO-1 (1) |
| blaOXA~~~blaOXA1 | 184 | blaOXA-1 (183) | blaOXA (1) |
| blaTEM1 | 117 | blaTEM-19 (2) | blaTEM-1 (115) |
| blaSHV187 | 7 | blaSHV-7 (4), blaSHV-12 (2) | blaSHV-11 (1) |

- bla families with an AMR call: 18; mixed: 5.
- ESBL/carbapenem carriers: 1201 isolates; of them in a mixed family: 518 (43%).

### Per allele (AMRFinder symbol): classification used and family placement

| symbol | class used | isolates | families (isolates) | in family 0 (dropped) |
|---|---|---:|---|---:|
| blaCTX-M-15 | ESBL/carbapenem | 823 | blaCTXM14~~~blaCTXM15 (685), 0 (71), blaCTXM~~~blaCTXM15 (68) | 71 |
| blaSHV-28 | other bla | 601 | blaSHV~~~blaSHV100~~~blaSHV187 (601) | 0 |
| blaTEM-1 | other bla | 478 | blaTEM~~~blaTEM1 (292), blaTEM1 (115), 0 (72) | 72 |
| blaKPC-2 | ESBL/carbapenem | 442 | blaKPC~~~blaKPC2 (442) | 0 |
| blaSHV-12 | ESBL/carbapenem | 258 | blaSHV~~~blaSHV100~~~blaSHV187 (186), 0 (70), blaSHV187 (2) | 70 |
| blaOXA-1 | ESBL/carbapenem | 258 | blaOXA~~~blaOXA1 (183), 0 (67), blaOXA1 (9) | 67 |
| blaSHV-11 | other bla | 179 | blaSHV~~~blaSHV100~~~blaSHV187 (138), 0 (40), blaSHV187 (1) | 40 |
| blaSHV-1 | other bla | 129 | blaSHV~~~blaSHV100~~~blaSHV187 (129) | 0 |
| blaSHV-27 | other bla | 34 | blaSHV~~~blaSHV100~~~blaSHV187 (34) | 0 |
| blaSHV-76 | other bla | 10 | blaSHV~~~blaSHV100~~~blaSHV187 (10) | 0 |
| blaFOX-5 | ESBL/carbapenem | 8 | blaFOX5 (8) | 0 |
| blaSHV-217 | other bla | 7 | blaSHV~~~blaSHV100~~~blaSHV187 (7) | 0 |
| blaNDM-1 | ESBL/carbapenem | 7 | blaNDM1 (7) | 0 |
| blaSHV-5 | ESBL/carbapenem | 6 | blaSHV~~~blaSHV100~~~blaSHV187 (6) | 0 |
| blaOXA-2 | other bla | 6 | blaOXA2 (6) | 0 |
| blaSHV | other bla | 5 | blaSHV~~~blaSHV100~~~blaSHV187 (5) | 0 |
| blaSHV-7 | ESBL/carbapenem | 5 | blaSHV187 (4), blaSHV~~~blaSHV100~~~blaSHV187 (1) | 0 |
| blaSHV-33 | other bla | 5 | blaSHV~~~blaSHV100~~~blaSHV187 (5) | 0 |
| blaSHV-205 | other bla | 4 | blaSHV~~~blaSHV100~~~blaSHV187 (4) | 0 |
| blaSHV-65 | ESBL/carbapenem | 4 | blaSHV~~~blaSHV100~~~blaSHV187 (4) | 0 |
| blaCTX-M-14 | ESBL/carbapenem | 4 | blaCTXM14~~~blaCTXM15 (4) | 0 |
| blaKPC-3 | ESBL/carbapenem | 4 | blaKPC~~~blaKPC2 (4) | 0 |
| blaKPC | ESBL/carbapenem | 4 | blaKPC~~~blaKPC2 (4) | 0 |
| blaSHV-31 | ESBL/carbapenem | 3 | blaSHV~~~blaSHV100~~~blaSHV187 (3) | 0 |
| blaSHV-187 | ESBL/carbapenem | 3 | blaSHV~~~blaSHV100~~~blaSHV187 (3) | 0 |
