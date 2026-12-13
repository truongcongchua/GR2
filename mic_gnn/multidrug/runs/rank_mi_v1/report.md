# Xếp hạng node theo MI (độ đo B), chỉ dùng train

Family: 16107; train isolate: 1142; min-support 5.

## Top-5 family theo thuốc (NMI)

| Thuốc | n train (R%, số isolate lớp thiểu số) | Điểm gộp | top family (NMI) |
|---|---|---|---|
| amikacin | 966 (R 0.09, thiểu số 89) | dùng | group_3620(0.53); group_224(0.50); group_415(0.50); ydcZ(0.50); group_3065(0.50) |
| ampicillin | 1133 (R 1.00, thiểu số 3) | LOẠI | group_2873(0.41); group_11659(0.40); group_7864(0.37); group_7878(0.36); group_7879(0.36) |
| ampicillin_sulbactam | 1095 (R 0.96, thiểu số 41) | dùng | group_5175(0.35); xerD~~~intI1(0.31); group_2016(0.30); group_1633(0.27); group_1693(0.27) |
| aztreonam | 1110 (R 0.89, thiểu số 126) | dùng | group_11553(0.10); group_1238(0.10); group_2949(0.09); group_1633(0.09); group_1693(0.09) |
| cefazolin | 1142 (R 0.96, thiểu số 42) | dùng | group_2016(0.30); group_5175(0.29); group_1633(0.29); group_1693(0.29); group_2949(0.27) |
| cefepime | 952 (R 0.70, thiểu số 286) | dùng | dfrA22~~~dfrA12(0.09); ccdB(0.09); ccdA(0.09); group_1006(0.09); tetR~~~acrR(0.09) |
| cefoxitin | 1040 (R 0.66, thiểu số 352) | dùng | xerD~~~tnpR(0.27); tnp~~~tnpA(0.27); blaKPC~~~blaKPC2(0.27); istB(0.26); tnp~~~istA(0.26) |
| ceftazidime | 1121 (R 0.95, thiểu số 58) | dùng | group_1633(0.28); group_1693(0.28); group_2949(0.26); group_1238(0.23); group_11312(0.23) |
| ceftriaxone | 1112 (R 0.97, thiểu số 36) | dùng | group_5175(0.32); group_2016(0.32); xerD~~~intI1(0.31); group_3853(0.30); group_1633(0.29) |
| cefuroxime_sodium | 1089 (R 0.96, thiểu số 39) | dùng | group_5175(0.36); group_2016(0.33); xerD~~~intI1(0.33); group_1633(0.30); group_1693(0.30) |
| ciprofloxacin | 1134 (R 0.93, thiểu số 77) | dùng | group_1693(0.36); group_1633(0.36); group_2949(0.33); group_5175(0.31); group_1238(0.29) |
| gentamicin | 1113 (R 0.44, thiểu số 490) | dùng | aac3IId~~~aac3IIe(0.78); group_3106(0.77); group_2693(0.72); group_7458(0.44); group_7459(0.43) |
| imipenem | 1117 (R 0.36, thiểu số 403) | dùng | blaKPC~~~blaKPC2(0.73); tnp~~~tnpA(0.73); istB(0.72); tnp~~~istA(0.71); group_3702(0.69) |
| levofloxacin | 1127 (R 0.90, thiểu số 111) | dùng | group_1633(0.39); group_1693(0.39); group_3015(0.35); group_2949(0.35); group_1477(0.31) |
| meropenem | 1098 (R 0.37, thiểu số 410) | dùng | tnp~~~tnpA(0.68); blaKPC~~~blaKPC2(0.68); istB(0.66); tnp~~~istA(0.66); xerD~~~tnpR(0.64) |
| nitrofurantoin | 580 (R 0.96, thiểu số 26) | LOẠI | group_577(0.24); group_1446(0.24); group_239(0.17); group_1149(0.17); group_1150(0.17) |
| piperacillin_tazobactam | 1032 (R 0.79, thiểu số 212) | dùng | blaKPC~~~blaKPC2(0.22); tnp~~~tnpA(0.22); istB(0.22); tnp~~~istA(0.22); xerD~~~tnpR(0.21) |
| tetracycline | 1030 (R 0.48, thiểu số 498) | dùng | tetRA(0.18); pecM~~~rhaT(0.18); tetA(0.18); group_3460(0.17); citB~~~traJ(0.14) |
| tobramycin | 904 (R 0.53, thiểu số 424) | dùng | group_1006(0.40); mobB~~~traM(0.30); mobC(0.30); cim(0.30); group_1066(0.30) |
| trimethoprim_sulfamethoxazole | 1142 (R 0.80, thiểu số 224) | dùng | group_5175(0.55); xerD~~~intI1(0.55); group_2016(0.36); folP~~~sul1(0.17); tetR~~~acrR(0.17) |

## Node mỗi isolate (hai split)

| k | trung vị node mang điểm>0 | Jaccard TB giữa 2 isolate (train) | Jaccard TB (val vs train) | % isolate có <k node điểm>0 |
|---|---|---|---|---|
| 100 | 1328 | 0.325 | 0.236 | 0% |
| 250 | 1328 | 0.309 | 0.209 | 0% |
| 500 | 1328 | 0.301 | 0.208 | 0% |
| 1000 | 1328 | 0.399 | 0.326 | 1% |
