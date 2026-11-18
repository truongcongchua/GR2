# Môi trường Python gr2

`gr2` là môi trường Python dành cho code dự án: Python 3.12, PyTorch 2.5.1 CUDA 12.1, NumPy và openpyxl. Máy chủ có NVIDIA RTX 2080 Ti; kiểm tra lại GPU đang rảnh trước khi chạy công việc dài bằng `nvidia-smi`. Các script bioinformatics vẫn gọi các môi trường công cụ riêng trong `mic_gnn/genome_processing/`.

Kích hoạt:

```bash
conda activate gr2
cd /media/data3/users/luongdth/KLEBSIELLA
python -c "import torch; print(torch.__version__, torch.cuda.is_available()); print(torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'Không có CUDA')"
```

Để chạy chia nhóm thử trên GPU, xem [hướng dẫn chia dữ liệu](HUONG_DAN_CHIA_DU_LIEU.md). Các script không dùng GPU sẽ vẫn chạy trên CPU dù đang ở trong `gr2`.

Để tạo lại môi trường trên máy khác có Conda, từ thư mục dự án chạy `conda env create -f environment.yml`. Lệnh này tải PyTorch CUDA và các phụ thuộc, cần kết nối mạng, đủ dung lượng và driver NVIDIA tương thích. `environment.yml` cố định các phiên bản chính, còn phiên bản phụ thuộc có thể thay đổi; xem [danh sách Conda](gr2-conda-explicit.txt) và [danh sách pip](gr2-pip-freeze.txt) để tham khảo chi tiết bản đang cài trên server.

Không cần cài PyTorch Geometric cho code hiện tại vì mô hình dùng PyTorch trực tiếp. Không cài hoặc thay driver NVIDIA bằng môi trường Conda này.
