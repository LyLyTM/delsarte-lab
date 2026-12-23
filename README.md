# delsarte-lab

Cận LP Delsarte cho mã nhị phân `A2(n, 6)`, theo hướng bài "Integer
Convolution Kernels and Strict Improvements of the Delsarte Linear
Programming Bound for Binary Codes" của Xing Liu (arXiv:2612.34344,
nộp 21/12/2026). Chỉ đọc abstract nên đây là tái dựng tường minh:

- `R_n = 1 + max sum_i x_i`, với `i` chẵn, `6 <= i <= n`
  (`x_i` là số từ mã trung bình ở khoảng cách `i` từ một từ mã,
  `x_0 = 1`),
- ràng buộc MacWilliams/Delsarte `C(n,k) + sum_i K_k(i) x_i >= 0`
  với mọi `k` (`K_k` là đa thức Krawtchouk),
- `x_i >= 0` và ràng buộc đóng gói `x_{n-2} + x_n <= 1`.

Abstract khẳng định `A2(n,6) <= floor(R_n) - 1` với mọi `n` chẵn
`>= 18`, `R_n` bằng cận Roos--de Vroedt, chứng chỉ chính xác
`A2(24,6) <= 24096`, `A2(26,6) <= 84236`, `A2(28,6) <= 291230`, và
local packing cải thiện `floor(R_n)` tại đúng 21/154 độ dài chẵn từ
18 tới 324. Lab giải LP bằng simplex hữu tỉ chính xác (Fraction, quy
tắc Bland), trích và kiểm chứng chứng chỉ đối ngẫu, rồi đối chiếu các
mốc đó. Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Phát hiện chính (benchmark 8 bảng, test 19 ca)

- **R_n có dạng đóng gọn bất ngờ.** Giá trị chính xác:
  `R_18 = 2048/3`, `R_24 = 843776/35`, `R_26 = 589824/7`
  (= `9 * 2^16 / 7`), `R_28 = 2621440/9` (= `10 * 2^18 / 9`),
  `R_36 = 2^29/11`. Mẫu số rút gọn của `R_n` với `n` chẵn 18..60
  chỉ gồm 21 giá trị nhỏ (3, 7, 9, 11, 15, 21, 35, ..., 1547) trong
  khi `R_n` tự nó tăng tới ~3,1e14 tại `n = 60`. Phần lẻ của `R_n` không bao giờ
  bằng 0 ở `n` chẵn 18..32 đã kiểm, và chỉ nhỏ hơn 0,05 tại
  `n = 62, 88` trong khoảng 18..120.
- **LP chặt ở độ dài nhỏ.** `R_10 = 6`, `R_12 = 24`, `R_14 = 64`,
  `R_16 = 256` đúng bằng kích thước mã tối ưu (n=16 là
  Nordstrom--Robinson). Vét cạn clique cho `A2(8,6) = 2`,
  `A2(9,6) = 4`, `A2(10,6) = 6` khớp Plotkin/LP.
- **Giới hạn khoảng cách chẵn là miễn phí tại mức LP.** Bỏ giới hạn
  chẵn (cho mọi `i >= 6`, không đóng gói) không đổi tối ưu ở mọi
  `n` chẵn 18..44 đã kiểm, chênh lệch đúng 0 hữu tỉ. Nhưng điều này
  chỉ đúng cho LP: phân phối khoảng cách của một mã thật vẫn có thể
  có khoảng cách lẻ, nên tính nguyên phải xử lý riêng (xem dưới).
- **Ràng buộc đóng gói cắn theo mẫu không đều.** Bỏ
  `x_{n-2} + x_n <= 1` làm `R_n` tăng tại đúng 24/52 độ dài chẵn
  18..120: 22, 26, 30, 34, rồi 40, 44, ..., 64, rồi 70, 74, ...,
  98, rồi 104, ..., 120. Mức tăng tương đối ~11% tại `n = 26`
  (9362,29 trên 84260,57) và ~5% tại `n = 44`. Tại các độ dài còn
  lại tối ưu tự nó đã có `x_{n-2} + x_n` bằng 0 hoặc 1 mà giá bóng
  bằng 0.
- **Chứng chỉ của abstract mạnh hơn `floor(R_n) - 1`.** Chênh lệch:
  `n = 24`: 24106 so 24096 (chênh 10), `n = 26`: chênh 23,
  `n = 28`: chênh 40, `n = 36`: chênh 653657 (1,36%),
  `n = 62`: chênh ~2,59e12 (0,23%). Tức phần cải thiện thật nằm
  ngoài LP thuần: hạt nhân chập nguyên và local packing của bài báo,
  không phải chỉ làm tròn xuống.
- **Chứng chỉ đối ngẫu thưa và kiểm chứng được.** Tại `n = 24`,
  `y_k > 0` chỉ tại `k = 1..7` và `k = 12` (giá trị 3/4, 9/20,
  9/28, 9/56, 3/28, 1/28, 3/140, 1/560), `z = 0`; `-f(i) = 1` đúng
  trên giá đỡ của `x` và khe tại `i = 22, 24` lớn tới 1170,29.
  Bỏ từng ràng buộc đang cắn: bỏ `k = 2` làm `R_24` phình từ
  24107,89 lên 13,1 triệu (gấp ~545 lần), bỏ `k = 12` chỉ lên
  33704,23. Ràng buộc `k` nhỏ mang gần như toàn bộ sức mạnh của LP.
- **LP thắng Hamming khoảng hai lần, đều đặn.** Tỉ số cận Hamming
  trên `R_n` nằm trong 1,90..2,38 với `n` chẵn 18..62, không có xu
  hướng rõ; tỉ số Singleton trên `R_n` tăng từ 12 (`n = 18`) tới
  126,86 (`n = 62`). Cận dưới Gilbert--Varshamov cách `R_n` khoảng
  ba bậc độ lớn ở `n = 62` (6,5e11 so 1,1e15).
- **Hạt nhân nguyên: `B_k` không nguyên, `M * B_k` mới nguyên.**
  Với `B_k = sum_i K_k(i) x_i` và `M = |C|`, ta có
  `M * B_k = sum_{wt(u)=k} S_u^2` với `S_u = sum_c (-1)^{u.c}`.
  Phản ví dụ 3 từ cho `B_k` phân số thật; mã Golay [24,12,8] dựng
  qua mã QR độ dài 23 cho `B_k` khác 0 chỉ tại `k = 0, 8, 12, 16,
  24`. Đồng dư bắt buộc: `M` lẻ thì `M * B_k` đồng dư `C(n,k)` mod
  8, `M` chẵn thì chia hết cho 4 — kiểm khớp trên mã tham lam thật
  `n = 12..18`. Hệ quả dùng được ngay: `M` lẻ buộc
  `B_k >= C(n,k)/M`; cộng ràng buộc này vào LP tại `n = 24` làm cận
  tụt đúng ~1,000000 (24107,885714 xuống 24106,885719) và loại ứng
  viên `M = floor(R_24) = 24107`, nhưng không loại được `M` lẻ tiếp
  theo — đúng chỗ bài báo cần hạt nhân chập nguyên mạnh hơn.
- **Trần Johnson từng khoảng cách không cắn.** Trần đệ quy
  `x_i <= A(n,6,i)` nằm trên giá trị tối ưu LP tại mọi `i` cho
  `n = 24, 26, 28, 36` (ví dụ `n = 24, i = 6`: `x_6 = 539,20` so
  trần 696; `i = 12`: 7373,60 so 29656), nên thêm các trần này vào
  LP không cải thiện gì. Cải thiện phải đến từ cấu trúc chung của
  các khoảng cách, không phải từng khoảng cách riêng lẻ.

## Chạy

```bash
python3 -m unittest discover -s tests   # 19 test
python3 -m benchmarks.bench             # 8 bảng, khoảng 80 giây
```

## Giới hạn

Chỉ đọc abstract của arXiv:2612.34344; định nghĩa LP ở đây là tái
dựng của lab và khớp các mốc số abstract công bố ở mức
`floor(R_n) - 1` trở lên, nhưng lab chưa tái lập được chứng chỉ
24096/84236/291230 hay local packing — chênh lệch đã đo ở trên là
phần chưa giải thích được bằng LP thuần. Khẳng định
`A2(n,6) <= floor(R_n) - 1` cho mọi `n` chẵn `>= 18` là của tác giả;
lab chỉ kiểm chứng LP và các hệ quả nguyên yếu hơn ở độ dài hữu hạn.

## English summary

Exact rational reconstruction of the Delsarte LP bound for binary
codes `A2(n, 6)` from the abstract of arXiv:2612.34344: even-distance
LP plus the packing constraint `x_{n-2} + x_n <= 1`, solved with a
Fraction simplex (Bland's rule) with verified dual certificates.
`R_24 = 843776/35`, `R_26 = 589824/7`, `R_28 = 2621440/9`,
`R_36 = 2^29/11`; the paper's certificates beat `floor(R_n) - 1` by
10/23/40 at `n = 24/26/28`. The even-distance restriction is free at
LP level, the packing constraint bites at 24 of 52 even lengths up
to 120, per-distance Johnson caps never bind, and the integrality
kernel `M * B_k = sum S_u^2` (with its mod-8 congruence) explains
exactly one unit of improvement for odd candidate sizes. Pure
standard library; 19 tests, 8 benchmark tables.
