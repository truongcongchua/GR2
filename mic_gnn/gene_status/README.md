# Trạng thái gene — bước thăm dò

`build_gene_status.py` tái sử dụng kết quả AMRFinderPlus đã hoàn thành để tạo trạng thái và quality mask. Panel thăm dò gồm `blaKPC`, `blaNDM`, `blaVIM`, `blaIMP`, và **chỉ allele `blaOXA-48`**; chưa bao phủ toàn bộ họ OXA-48, OmpK35/OmpK36 hoặc panel cuối của mục 2.1. Danh sách tên allele được lấy từ `AMRProt.fa` đã khóa phiên bản, không học từ cohort. Không dùng đầu ra này làm panel cuối khi chưa mở rộng và kiểm tra phạm vi.

Chạy từ thư mục gốc (cần PyTorch có CUDA khi chọn `cuda`):

```bash
/media/data3/users/luongdth/anaconda3/envs/gr1/bin/python mic_gnn/gene_status/build_gene_status.py \
  --output mic_gnn/gene_status/run_moi --device cuda
```

Đầu ra được tạo trong thư mục mới: `panel.tsv` là danh mục tham chiếu, `gene_states.tsv` là bảng isolate × gene, `evidence.tsv` giữ từng hit, `sample_summary.tsv` là thống kê và `metadata.json` ghi cấu hình, hash và tổng số. `quality_mask` bằng 1 cho `present` hoặc `not_detected`, 0 cho `unknown`; đây là mask trạng thái theo quy tắc công cụ, không phải xác suất hay bảo đảm dữ liệu hoàn hảo.

`present` là có hit AMRFinder khớp tên panel, không đánh dấu partial và có tọa độ hợp lệ cách mép contig ít nhất 100 bp. Nếu chỉ có hit partial, sát mép hoặc tọa độ lỗi thì là `unknown`. Mẫu thiếu dữ liệu, lỗi, không đủ điều kiện QC, có cờ assembly hoặc không xác thực được phiên bản DB/cấu hình tìm kiếm cũng là `unknown`. `not_detected` chỉ nói tìm kiếm hợp lệ không báo tên thuộc panel: không chứng minh gene vắng về mặt sinh học, và không bao gồm allele không thuộc danh mục hoặc biến thể mà AMRFinder không nhận dạng. Quy tắc khoảng cách 100 bp là ngưỡng thăm dò, cần kiểm chứng. Chưa xử lý riêng trường hợp assembly đứt không để lại hit nhận biết được.

AMRFinder và đọc file chạy CPU; CUDA chỉ tổng hợp thống kê, không tăng tốc bước gọi gene. Có thể dùng `--device cpu` để chạy không cần PyTorch. Code không thay thế bước tìm porin, allele, kiểm tra assembly hoặc xây panel hoàn chỉnh.
