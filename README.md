# wbinom-lab — Đầu vào cực đại của tổng nhị thức từng phần có trọng số, mô phỏng chính xác

Mô phỏng chính xác bài báo S. P. Glasby, *The maximizing input for a
weighted partial sum of binomial coefficients*
([arXiv:2612.27894](https://arxiv.org/abs/2612.27894), nộp 17/12/2026).
Với `omega > 1`, `0 <= r <= m`:

- `g(r) = omega^{-r} * sum_{i=0}^r C(m, i)` là đơn điệu một đỉnh
  (unimodal), đầu vào cực đại `r_0(omega, m)` thỏa
  `g(0) < ... < g(r_0-1) <= g(r_0) > ... > g(m) = (2/omega)^m`.
- **Theorem 1.1**: `floor((m+2)/(omega+1)) <= r_0 <=
  ceil((m-k(omega))/(omega+1))` với
  `k(omega) = ceil(omega - 2 - 2/(omega-1))`.
- **Corollary 6.2**: khi `omega > sqrt(3)`, `r_0` chỉ lệch tối đa 1
  so với cận dưới `floor((m+2)/(omega+1))`.

## Mô hình

Mọi tính toán đều chính xác bằng `fractions.Fraction` (thư viện chuẩn
thuần): hai oracle độc lập cho `r_0` (so sánh trực tiếp các giá trị
`g`, và điểm cắt `h_m(r) = C(m,r)/s_m(r-1) >= omega-1` theo
Lemma 2.1), liên phân số (2) với các đầu `H_j`, cận Lemma 2.2/5.1,
đẳng thức Lemma 5.3, ngưỡng phụ `M_1/M_2` của Theorem 4.1, và một
truy hồi `Decimal` 50 chữ số (đối chiếu khớp oracle chính xác ở
`m <= 900`) để thăm dò `m` rất lớn. Omega vô tỉ (`sqrt(2)`,
`sqrt(3)`, tỉ lệ vàng) được xử lý bằng khoảng hữu tỉ bao quanh.

## Phát hiện chính (benchmark 15 bảng)

- **Theorem 1.1 đúng tuyệt đối** trên lưới 12 giá trị omega từ
  `101/100` tới `100`, mọi `m <= 300`. Độ rộng khoảng chặn bùng nổ
  khi `omega -> 1+` (rộng 99–100 tại `omega = 101/100`, `k = -200`)
  trong khi khe hở thật `r_0 - lo` tối đa chỉ 15; cận trên không bao
  giờ chạm được ở `omega <= 11/10` trên lưới này, còn cận dưới chạm
  301/301 lần khi omega nguyên `>= 3`.
- **Ngưỡng sqrt(3) sắc nhưng không phải ngưỡng khe hở 1 thật**:
  khe hở tối đa (m <= 400) giảm 10, 7, 5, 4, 3, 2 theo omega
  1,05 → 1,65 và đã bằng 1 từ omega = 1,70, trước sqrt(3) ≈ 1,7321;
  tại đúng `omega = sqrt(3)` (khoảng hữu tỉ, m <= 200) khe hở vẫn
  thuộc {0, 1}. Ngược lại `omega = 5/3 < sqrt(3)` không có khe hở 2
  nào tới m = 300, trong khi `omega = 3/2` có 62/301 lần khe hở 2.
- **Công thức đúng tuyệt đối**: omega nguyên `>= 3` cho
  `r_0 = floor((m+2)/(omega+1))` không ngoại lệ (m <= 300);
  `omega = 2` cho `r_0 = floor(m/3)+1` trừ đúng
  `m in {0, 3, 6, 9, 12}` (bài báo trích tập {0,1,3,6,9,12} từ tài
  liệu trước; tại m = 1 công thức vẫn đúng nhờ hoà `g(0) = g(1)`).
- **Khẳng định Mục 6 cho omega = 3/2 đúng và ngưỡng 213 là sắc**:
  `r_0 = floor((2m+11)/5)` đúng mọi `213 <= m < 1200`, sai tại
  m = 212 (`r_0 = 86` so với 87) và 72 giá trị m < 213.
- **Công thức tuần hoàn theo m mod (p+q)**: đại lượng
  `e(m) = (p+q) r_0 - q m` ổn định theo từng lớp dư với các giá trị
  là một dãy nguyên liên tiếp, tức `r_0 = floor((q m + C)/(p+q))`
  với một hằng số C duy nhất (C = 11 cho 3/2, 14 cho 5/3, 6 cho 5/2,
  10 cho 7/3, 5 cho 7/2, 3 cho 2/1, 2 cho 3/1). Nhưng ổn định đến
  rất muộn gần omega = 1: với 4/3, cực đại của e còn tăng 22 → 23
  giữa m ≈ 900 và m ≈ 1500 (dù M_2 = 701); với 6/5 và 11/10, e vẫn
  trôi lên tại m = 20000 (M_2 tương ứng 5149 và 80599, đúng công
  thức Remark 4.2 `8q^4 + 6q^2 - 1`).
- **g log-lõm chứ không chỉ một đỉnh**: 0 vi phạm
  `g(r)^2 >= g(r-1) g(r+1)` trên mọi lưới kiểm tra; `h_m` và
  `t(r) = s(r+1)/s(r)` giảm nghiêm ngặt đúng Lemma 2.1(a)/5.2.
- **Liên phân số hội tụ rất nhanh xa tâm**: sai số của đầu `H_j`
  giảm khoảng 5–30 lần mỗi bước; tại (m, r) = (400, 40) đầu H_3 đã
  sai dưới 2,1e-9, trong khi gần tâm (400, 160) H_6 còn sai 1,05e-5.
  Thứ tự đầu (3) `H_0 < H_2 < ... < H_r < ... < H_3 < H_1` đúng
  chính xác. Lemma 5.1 đúng trên 14.089 bộ (omega, m, r) thỏa
  (H1)(H2), tỉ số lớn nhất so với cận trên là 0,997783.
- **Hai lỗi biên nhỏ trong bài báo**: Lemma 2.3 sai tại đúng điểm
  hoà (omega, m) = (2, 1) (`r_0 = 1` nhưng cận cho 0); Lemma 2.2
  phát biểu bất đẳng thức nghiêm ngặt nhưng tại r = 0 hai vế đều
  bằng 1. Ngoài các điểm biên này cả hai đều đúng trên lưới kiểm tra.
- **Cận trên dạng floor thất bại là chuyện thường**: thay `ceil`
  bằng `floor` trong Theorem 1.1 sai 225/301 lần tại omega = 7/4,
  274/301 tại omega = 10, 298/301 tại omega = 100 — mạnh hơn nhiều
  họ ngoại lệ tầm thường m < k_0 mà bài báo nêu; nhưng tại
  omega <= 11/10 không sai lần nào tới m = 300 vì khoảng chặn quá rộng.
- `r_0(m+1) - r_0(m) in {0, 1}` luôn, `r_0` không tăng theo omega;
  hoà `g(r-1) = g(r)` với r > 1 tồn tại thật (21 trường hợp trên lưới
  hữu tỉ nhỏ, ví dụ omega = 4/3, m = r = 2).

## Chạy

```bash
python3 -m unittest discover -s tests   # 26 test
python3 benchmarks/bench_wbinom.py      # 15 bảng, ~20 giây
```

## English summary

Exact rational simulation of Glasby's maximizing input
`r_0(omega, m)` for `g(r) = omega^{-r} sum_{i<=r} C(m, i)`
(arXiv:2612.27894). Theorem 1.1 and Corollary 6.2 hold on every
tested grid; the sqrt(3) threshold is not where the gap first drops
to 1 (that happens near omega = 1.70, and already at sqrt(3)
itself); the Section 6 formula for omega = 3/2 holds from m = 213
onwards with 213 sharp; the eventual periodic formula
`r_0 = floor((qm + C)/(p+q))` is confirmed for several p/q but
stabilizes extremely late near omega = 1 (e still drifting at
m = 20000 for omega = 11/10, where M_2 = 80599); g is log-concave,
not merely unimodal; and two boundary slips in the paper are
isolated (Lemma 2.3 at the tie (2, 1), Lemma 2.2 at r = 0).
Standard library only.
