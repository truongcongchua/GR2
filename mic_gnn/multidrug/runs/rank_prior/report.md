# Xếp hạng node theo prior sinh học (độ đo F) — không nhãn, không huấn luyện

Nguồn danh sách AMR: AMRFinder (bảng nối `amrfinder_exact_links.tsv`, type AMR). CARD **không** dùng (không có bản local, không có RGI). Danh sách curated tay: 44 gene điều hòa/porin/efflux/đích thuốc; khớp 60 family.
Operon: cùng contig, cùng strand, chuỗi gen liên tiếp khoảng cách ≤ 200 bp, tối đa 6 bước mỗi phía. Vùng gần: ≤ 5000 bp (T2), ≤ 15000 bp (T3). Seed mở rộng: protein AMR (không phải đột biến điểm) có family xuất hiện ≤ 90% isolate train. Train 1142, validation 164.

## Kích thước tập node mỗi isolate

| tập | trung vị | p10–p90 | isolate rỗng | Jaccard 2 isolate train | Jaccard val-train |
|---|---|---|---|---|---|
| T0 | 14 | 9–17 | 0 | 0.454 | 0.384 |
| T0c | 64 | 57–68 | 0 | 0.805 | 0.738 |
| T1 | 69 | 58–76 | 0 | 0.735 | 0.676 |
| T2 | 76 | 64–86 | 0 | 0.651 | 0.604 |
| T3 | 81 | 65–100 | 0 | 0.595 | 0.563 |

Protein AMR/isolate (trung vị): tất cả 12; không tính đột biến điểm 11; seed mở rộng được 6.
Isolate không có seed mở rộng (chỉ gen nội tại): 55/1306.

## Trùng với top-10 node theo MI (Idea 9) từng thuốc

Với mỗi thuốc: lấy 10 node NMI cao nhất (train), rồi tính tỉ lệ isolate **mang node đó** mà node nằm trong tập prior. Cột cuối: tỉ lệ nền = % node mang bởi isolate nằm trong tập (mọi node).

| thuốc | dùng MI? | T0 | T0c | T1 | T2 | T3 | node top-1 | top-1 trong T3 |
|---|---|---|---|---|---|---|---|---|
| amikacin | có | 0% | 0% | 0% | 0% | 0% | group_3620 (0.53) | 0% |
| ampicillin | loại | 0% | 0% | 0% | 0% | 0% | group_2873 (0.41) | 0% |
| ampicillin_sulbactam | có | 11% | 11% | 24% | 33% | 33% | pm:parC_S80I (0.39) | nan% |
| aztreonam | có | 11% | 11% | 11% | 11% | 11% | group_11553 (0.10) | 0% |
| cefazolin | có | 11% | 11% | 35% | 39% | 39% | pm:parC_S80I (0.33) | nan% |
| cefepime | có | 39% | 49% | 52% | 62% | 62% | dfrA22~~~dfrA12 (0.09) | 100% |
| cefoxitin | có | 20% | 20% | 20% | 69% | 96% | xerD~~~tnpR (0.27) | 94% |
| ceftazidime | có | 11% | 11% | 11% | 11% | 11% | group_1693 (0.28) | 0% |
| ceftriaxone | có | 11% | 11% | 16% | 24% | 24% | pm:parC_S80I (0.38) | nan% |
| cefuroxime_sodium | có | 11% | 11% | 16% | 24% | 24% | pm:parC_S80I (0.40) | nan% |
| ciprofloxacin | có | 11% | 11% | 16% | 24% | 24% | pm:parC_S80I (0.52) | nan% |
| gentamicin | có | 10% | 10% | 30% | 30% | 31% | aac3IId~~~aac3IIe (0.78) | 99% |
| imipenem | có | 10% | 10% | 10% | 69% | 96% | tnp~~~tnpA (0.73) | 99% |
| levofloxacin | có | 11% | 11% | 11% | 11% | 11% | pm:parC_S80I (0.53) | nan% |
| meropenem | có | 10% | 10% | 10% | 69% | 96% | tnp~~~tnpA (0.68) | 99% |
| nitrofurantoin | loại | 11% | 11% | 11% | 11% | 11% | group_1446 (0.24) | 0% |
| piperacillin_tazobactam | có | 10% | 10% | 10% | 69% | 96% | blaKPC~~~blaKPC2 (0.22) | 100% |
| tetracycline | có | 10% | 10% | 10% | 34% | 34% | tetRA (0.18) | 99% |
| tobramycin | có | 0% | 0% | 3% | 4% | 5% | group_1006 (0.40) | 25% |
| trimethoprim_sulfamethoxazole | có | 49% | 59% | 73% | 81% | 81% | group_5175 (0.55) | 44% |

Tỉ lệ nền (node bất kỳ của isolate nằm trong tập): T0 0.3%; T0c 1.3%; T1 1.4%; T2 1.5%; T3 1.6%.

## Hai danh sách so với nhau (MI union kd=25 và prior)

| tập prior | % node MI nằm trong prior | % node prior nằm trong MI |
|---|---|---|
| T0 | 3.7% | 43.9% |
| T0c | 4.9% | 12.9% |
| T1 | 7.6% | 18.1% |
| T2 | 10.5% | 22.7% |
| T3 | 11.9% | 23.6% |
