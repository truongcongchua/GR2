# Kiểm tra xếp hạng MI

## 2. Top-k có trùng gene AMR / phần tử di động không?

AMR = family có protein mang cờ AMRFinder (không tính đột biến điểm); MGE = cờ transposase/integrase/recombinase/tiếp hợp (regex Bakta). "Nền" = tỉ lệ AMR (MGE) trong **tất cả** family mà isolate mang; "Thu hồi" = % family AMR của isolate nằm trong top-k.

| split | tập chọn | % top-k là AMR | nền AMR | thu hồi AMR | % top-k là MGE | nền MGE |
|---|---|---|---|---|---|---|
| train | max_k100 | 0.9% | 0.2% | 7.4% | 12.3% | 2.1% |
| train | max_k250 | 1.0% | 0.2% | 20.0% | 10.3% | 2.1% |
| train | max_k500 | 0.8% | 0.2% | 30.7% | 9.4% | 2.1% |
| train | union_kd10 | 5.0% | 0.2% | 31.7% | 15.8% | 2.1% |
| train | union_kd25 | 2.8% | 0.2% | 36.7% | 13.7% | 2.1% |
| train | union_kd50 | 1.6% | 0.2% | 37.1% | 12.2% | 2.1% |
| validation | max_k100 | 0.5% | 0.2% | 4.8% | 16.2% | 2.5% |
| validation | max_k250 | 0.5% | 0.2% | 12.7% | 13.2% | 2.5% |
| validation | max_k500 | 0.5% | 0.2% | 25.2% | 11.2% | 2.5% |
| validation | union_kd10 | 3.5% | 0.2% | 26.1% | 15.7% | 2.5% |
| validation | union_kd25 | 1.7% | 0.2% | 26.5% | 13.8% | 2.5% |
| validation | union_kd50 | 1.0% | 0.2% | 26.5% | 11.9% | 2.5% |

## 3. Điểm mù: đột biến điểm trong gene lõi

| family | thuốc | % isolate train mang family | số allele khác nhau | NMI(có/không family) | NMI(allele) | allele phổ biến nhất (n, %R) |
|---|---|---|---|---|---|---|
| gyrA | ciprofloxacin | 100% | 1 | 0.000 | 0.000 (allele 0) | 0: n=1134, R=93% |
| parC | ciprofloxacin | 100% | 1 | 0.000 | 0.000 (allele 0) | 0: n=1133, R=93% |
| ompC~~~nmpC~~~ompK36 | meropenem | 100% | 1 | 0.001 | 0.001 (allele 0) | 0: n=1097, R=37% |
| ompK35~~~ompC | ceftazidime | 100% | 1 | 0.000 | 0.000 (allele 0) | 0: n=1121, R=95% |
