# Seed rule vs family 0 (acquired genes dropped as seeds)

1306 isolates (train 1142). Seed rule A: AMRFinder non-point protein is a seed only if its family is in <= 90% of train isolates; family 0 is in 100% so it never seeds.

- Non-point AMR gene calls: 13601; dropped as seeds: 6697 (49.2%).
- Isolates with >=1 non-point call: 1306; with >=1 dropped call: 1306; with ALL calls dropped (no seed at all): 55.

## Dropped calls by symbol (top 30)

| symbol | calls | dropped | family of dropped | isolates affected | in family 0 |
|---|---:|---:|---|---:|---:|
| emrD | 1305 | 1305 | emrD (1305) | 1305 | 0 |
| oqxA | 1235 | 1235 | oqxA (1235) | 1235 | 0 |
| fosA | 1165 | 1165 | group_1402 (1165) | 1165 | 0 |
| blaSHV-28 | 601 | 601 | blaSHV~~~blaSHV100~~~blaSHV187 (601) | 601 | 0 |
| oqxB19 | 600 | 600 | oqxB~~~oqxB14 (600) | 600 | 0 |
| oqxB | 507 | 507 | oqxB~~~oqxB14 (507) | 507 | 0 |
| blaSHV-12 | 258 | 256 | family 0 (70), blaSHV~~~blaSHV100~~~blaSHV187 (186) | 256 | 70 |
| blaSHV-11 | 179 | 178 | blaSHV~~~blaSHV100~~~blaSHV187 (138), family 0 (40) | 178 | 40 |
| sul1 | 547 | 152 | family 0 (152) | 152 | 152 |
| blaSHV-1 | 129 | 129 | blaSHV~~~blaSHV100~~~blaSHV187 (129) | 129 | 0 |
| oqxB32 | 86 | 86 | oqxB~~~oqxB14 (86) | 86 | 0 |
| blaTEM-1 | 479 | 72 | family 0 (72) | 72 | 72 |
| blaCTX-M-15 | 824 | 71 | family 0 (71) | 71 | 71 |
| blaOXA-1 | 259 | 67 | family 0 (67) | 67 | 67 |
| blaSHV-27 | 34 | 34 | blaSHV~~~blaSHV100~~~blaSHV187 (34) | 34 | 0 |
| oqxB25 | 31 | 31 | oqxB~~~oqxB14 (31) | 31 | 0 |
| aph(4)-Ia | 26 | 26 | family 0 (26) | 26 | 26 |
| aac(3)-IVa | 24 | 24 | family 0 (24) | 24 | 24 |
| oqxA11 | 14 | 14 | oqxA (14) | 14 | 0 |
| oqxB14 | 12 | 12 | oqxB~~~oqxB14 (12) | 12 | 0 |
| oqxB5 | 12 | 12 | oqxB~~~oqxB14 (12) | 12 | 0 |
| oqxA10 | 10 | 10 | oqxA (10) | 10 | 0 |
| blaSHV-76 | 10 | 10 | blaSHV~~~blaSHV100~~~blaSHV187 (10) | 10 | 0 |
| fosA10 | 9 | 9 | group_1402 (9) | 9 | 0 |
| blaSHV-217 | 7 | 7 | blaSHV~~~blaSHV100~~~blaSHV187 (7) | 7 | 0 |
| fosA5 | 7 | 7 | group_1402 (7) | 7 | 0 |
| dfrA19 | 7 | 7 | family 0 (7) | 7 | 7 |
| blaSHV-5 | 6 | 6 | blaSHV~~~blaSHV100~~~blaSHV187 (6) | 6 | 0 |
| blaSHV | 5 | 5 | blaSHV~~~blaSHV100~~~blaSHV187 (5) | 5 | 0 |
| blaSHV-33 | 5 | 5 | blaSHV~~~blaSHV100~~~blaSHV187 (5) | 5 | 0 |

- Dropped calls that are family 0: 544 (8.1% of dropped); the rest are high-frequency families (blaSHV, fosA, oqxAB, emrD...).
- Isolates with >=1 AMR call in family 0: 296 (22.7%).

## Effect on node sets (median size / isolates whose set changes / median nodes added vs A)

| variant | tier | median size | isolates changed | median added (changed only) | mean added |
|---|---|---:|---:|---:|---:|
| A | T1 | 67 | 0 | 0 | 0.0 |
| A | T2 | 74 | 0 | 0 | 0.0 |
| A | T3 | 79 | 0 | 0 | 0.0 |
| B | T1 | 71 | 1306 | 4 | 4.3 |
| B | T2 | 117 | 1306 | 42 | 41.4 |
| B | T3 | 185 | 1306 | 106 | 104.0 |
| C | T1 | 67 | 203 | 2 | 0.4 |
| C | T2 | 74 | 259 | 3 | 0.7 |
| C | T3 | 80 | 221 | 3 | 0.9 |
| D | T1 | 68 | 1195 | 1 | 1.3 |
| D | T2 | 102 | 1305 | 28 | 27.3 |
| D | T3 | 151 | 1305 | 73 | 70.1 |
| C | T1 (fam-0 isolates vs other) | median added 2 vs 0 | | | |
| C | T2 (fam-0 isolates vs other) | median added 2 vs 0 | | | |
| D | T1 (fam-0 isolates vs other) | median added 3 vs 1 | | | |
| D | T2 (fam-0 isolates vs other) | median added 25 vs 30 | | | |
