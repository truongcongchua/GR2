# Xếp hạng node theo MI (độ đo B) — v2: ghép top-k từng thuốc + node đột biến điểm

Node: 16107 family + 93 đột biến điểm (từ vựng lấy trên train). Train 1142 isolate, validation 164. min-support 5, min-minority 30, min-nmi 0.02.

## Top-5 node theo thuốc (NMI)

| Thuốc | n train | Chọn lọc | top node (NMI) |
|---|---|---|---|
| amikacin | 966 (R 0.09, thiểu số 89) | dùng | group_3620(0.53); group_4125(0.50); ydcZ(0.50); group_224(0.50); group_3065(0.50) |
| ampicillin | 1133 (R 1.00, thiểu số 3) | LOẠI | group_2873(0.41); group_11659(0.40); group_7864(0.37); group_7870(0.36); group_7874(0.36) |
| ampicillin_sulbactam | 1095 (R 0.96, thiểu số 41) | dùng | pm:parC_S80I(0.39); group_5175(0.35); pm:gyrA_S83I(0.34); xerD~~~intI1(0.31); group_2016(0.30) |
| aztreonam | 1110 (R 0.89, thiểu số 126) | dùng | group_11553(0.10); group_1238(0.10); pm:parC_S80I(0.09); group_2949(0.09); pm:gyrA_S83I(0.09) |
| cefazolin | 1142 (R 0.96, thiểu số 42) | dùng | pm:parC_S80I(0.33); pm:gyrA_S83I(0.33); group_2016(0.30); group_5175(0.29); group_1693(0.29) |
| cefepime | 952 (R 0.70, thiểu số 286) | dùng | dfrA22~~~dfrA12(0.09); ccdB(0.09); ccdA(0.09); group_1006(0.09); tetR~~~acrR(0.09) |
| cefoxitin | 1040 (R 0.66, thiểu số 352) | dùng | xerD~~~tnpR(0.27); tnp~~~tnpA(0.27); blaKPC~~~blaKPC2(0.27); istB(0.26); tnp~~~istA(0.26) |
| ceftazidime | 1121 (R 0.95, thiểu số 58) | dùng | group_1693(0.28); group_1633(0.28); group_2949(0.26); pm:parC_S80I(0.25); group_1238(0.23) |
| ceftriaxone | 1112 (R 0.97, thiểu số 36) | dùng | pm:parC_S80I(0.38); pm:gyrA_S83I(0.32); group_5175(0.32); group_2016(0.32); xerD~~~intI1(0.31) |
| cefuroxime_sodium | 1089 (R 0.96, thiểu số 39) | dùng | pm:parC_S80I(0.40); group_5175(0.36); pm:gyrA_S83I(0.34); group_2016(0.33); xerD~~~intI1(0.33) |
| ciprofloxacin | 1134 (R 0.93, thiểu số 77) | dùng | pm:parC_S80I(0.52); pm:gyrA_S83I(0.45); group_1693(0.36); group_1633(0.36); group_2949(0.33) |
| gentamicin | 1113 (R 0.44, thiểu số 490) | dùng | aac3IId~~~aac3IIe(0.78); group_3106(0.77); group_2693(0.72); group_7458(0.44); group_7459(0.43) |
| imipenem | 1117 (R 0.36, thiểu số 403) | dùng | tnp~~~tnpA(0.73); blaKPC~~~blaKPC2(0.73); istB(0.72); tnp~~~istA(0.71); xerD~~~tnpR(0.69) |
| levofloxacin | 1127 (R 0.90, thiểu số 111) | dùng | pm:parC_S80I(0.53); pm:gyrA_S83I(0.45); group_1693(0.39); group_1633(0.39); group_2949(0.35) |
| meropenem | 1098 (R 0.37, thiểu số 410) | dùng | tnp~~~tnpA(0.68); blaKPC~~~blaKPC2(0.68); istB(0.66); tnp~~~istA(0.66); group_3702(0.64) |
| nitrofurantoin | 580 (R 0.96, thiểu số 26) | LOẠI | group_1446(0.24); group_577(0.24); pm:parC_S80I(0.20); pm:gyrA_S83I(0.19); group_239(0.17) |
| piperacillin_tazobactam | 1032 (R 0.79, thiểu số 212) | dùng | blaKPC~~~blaKPC2(0.22); tnp~~~tnpA(0.22); istB(0.22); tnp~~~istA(0.22); xerD~~~tnpR(0.21) |
| tetracycline | 1030 (R 0.48, thiểu số 498) | dùng | tetRA(0.18); tetA(0.18); pecM~~~rhaT(0.18); group_3460(0.17); citB~~~traJ(0.14) |
| tobramycin | 904 (R 0.53, thiểu số 424) | dùng | group_1006(0.40); mobC(0.30); mobB~~~traM(0.30); cim(0.30); group_1066(0.30) |
| trimethoprim_sulfamethoxazole | 1142 (R 0.80, thiểu số 224) | dùng | group_5175(0.55); xerD~~~intI1(0.55); group_2016(0.36); folP~~~sul1(0.17); tetR~~~acrR(0.17) |

## Chế độ max (điểm gộp = max NMI)

| k | trung vị kích thước | Jaccard 2 isolate train | Jaccard val-train | % node là đột biến điểm |
|---|---|---|---|---|
| 100 | 100 | 0.329 | 0.238 | 1.6% |
| 250 | 250 | 0.305 | 0.213 | 1.2% |
| 500 | 500 | 0.312 | 0.215 | 0.6% |

## Chế độ union (top-kd từng thuốc rồi hợp)

Số thuốc tham gia: 18 (amikacin, ampicillin_sulbactam, aztreonam, cefazolin, cefepime, cefoxitin, ceftazidime, ceftriaxone, cefuroxime_sodium, ciprofloxacin, gentamicin, imipenem, levofloxacin, meropenem, piperacillin_tazobactam, tetracycline, tobramycin, trimethoprim_sulfamethoxazole).

| kd | trung vị kích thước | p10–p90 | Jaccard 2 isolate train | Jaccard val-train | % node là đột biến điểm |
|---|---|---|---|---|---|
| 10 | 82 | 76–90 | 0.314 | 0.244 | 2.7% |
| 25 | 173 | 155–187 | 0.331 | 0.257 | 1.6% |
| 50 | 298 | 258–347 | 0.338 | 0.274 | 1.0% |

## Đột biến điểm có được giữ không?

Với mỗi đột biến, % isolate (train+validation) **mang nó** mà vẫn **giữ nó** sau khi chọn.

| đột biến | số isolate mang | max k=100 | max k=500 | union kd=10 | union kd=50 | NMI cao nhất (thuốc) |
|---|---|---|---|---|---|---|
| gyrA_S83I | 997 | 61% | 100% | 100% | 100% | 0.45 (ciprofloxacin) |
| gyrA_D87N | 730 | 8% | 100% | 26% | 100% | 0.25 (levofloxacin) |
| parC_S80I | 1048 | 100% | 100% | 100% | 100% | 0.53 (levofloxacin) |
| gyrA_S83F | 128 | 0% | 30% | 0% | 0% | 0.06 (meropenem) |
| parC_E84K | 80 | 0% | 0% | 0% | 0% | 0.05 (gentamicin) |
| ompK35_E42RfsTer47 | 386 | 100% | 100% | 100% | 100% | 0.48 (amikacin) |
