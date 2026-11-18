Em đã viết hướng dẫn chèn code cho từng slide, kèm sẵn đoạn code rút gọn để dán, trong file [docs/CHEN_CODE_BAO_CAO_TUAN_7.md](docs/CHEN_CODE_BAO_CAO_TUAN_7.md). Bản tóm tắt ở dưới.

## Thứ tự slide sau khi chèn

| Vị trí | Slide | Code |
|---|---|---|
| Trang 4 | Kiến trúc tổng thể | giữ nguyên |
| **5a** | (1) Encoder protein, tách từ trang 5 | không có code; liệt kê đủ 5 vector (242 + 128 + 12 + 16 + 8 → 64) |
| **A1** | Trích chọn đặc trưng: biến thể | vòng lặp gióng hàng sinh sự kiện, `event_features` |
| **A2** | Trích chọn đặc trưng: CNN chuỗi | `SequenceCNN`, dòng ghép 5 vector (model.py:120) |
| Trang 7 | (2) Đồ thị G1 | giữ, sửa một dòng |
| **A3** | Dựng đồ thị G1 | hạt giống, bán kính 5, node 22 đặc trưng, cạnh ≤ 3 |
| Trang 8 | G1 v1/v2 | sửa bảng |
| **A4** | Truyền tin trên G1 | `_context` (dòng residual α trùng công thức trên trang 8), `GatedLayer` |
| **A5** | Ba cách ghép bối cảnh | v1 `dual`, v2 bản đầu `replace`, v2 bản sửa `gated` |
| **5b** | (3) Attention, (4) MLP thuốc, (6) MLP chung | phần còn lại của trang 5 chuyển xuống đây |
| **A6** | Attention theo thuốc và head | attention 4 head, μ = trung bình + Δ, σ; fingerprint Morgan |
| **A7** | Loss NLL có xét cận | 4 công thức theo loại nhãn, trung bình theo thuốc |
| **A8** | Vòng lặp huấn luyện | AdamW, clip 5, chọn checkpoint theo validation, early stop 20 |
| **A9** | Đánh giá | `predicted_class`, VME/ME, MAE/EA |
| Trang 9 | Kết quả | thêm chú thích nguồn số liệu dưới bảng |
| 10–12, 16 | Phần tử di động, Thank you | giữ |

Lý do chuyển phần (3)(4)(6) xuống sau phần G1: theo luồng dữ liệu, protein đi qua encoder, rồi G1, rồi attention, rồi head. Thứ tự này cũng khớp với 4 phần thầy yêu cầu: đặc trưng → đồ thị → huấn luyện → đánh giá.

## Bố cục mỗi slide code

- Header giữ kiểu đỏ HUST, ghi "MÃ NGUỒN", kèm tiêu đề phụ như "(2) Đồ thị G1".
- Khung code bên trái chiếm khoảng 60% chiều ngang, font mono 11–12pt, dòng đầu ghi `tên_file:số_dòng`. Bên phải là 3–4 gạch đầu dòng giải thích.
- Tô vàng dòng quan trọng nhất của mỗi slide, ví dụ dòng `(1-α)·c + α·c0` ở A4 hay `u[nodes] = hs + gate*...` ở A5.
- Copy code từ VS Code rồi dán vào PowerPoint bằng "Keep Source Formatting" sẽ giữ được màu cú pháp.

## Sửa trong file hiện tại

1. **Trang 8, hàng "Ghép bối cảnh":** v1 trong code là nhánh riêng (pool rồi nối), không phải "thay vector gene". "Thay vector gene" là bản đầu của v2. Các dòng v2 ở trang 9 là bản có cổng (`gate2ir_*`). Bảng ba cột thay thế có trong file.
2. **Trang 7:** "vị trí trong cửa sổ" cần sửa thành "số gene còn lại về hai phía đầu contig (tối đa 5)".
3. **Trang 5:** chữ "(3) Attention" đè lên danh sách vector; tách thành 5a và 5b như bảng trên.
4. **Các trang khác:** xóa trang 6 (trùng trang 5) và các trang trống 13–15; sửa số trang (hiện đều là "4"); thay chữ mẫu "PRESENTATION TITLE" ở trang 3.

Tổng cộng thêm 9 slide code. Nếu cần rút gọn, có thể gộp A1+A2, A4+A5, A7+A8, còn 6 slide.