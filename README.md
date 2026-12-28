# dicke-lab

Mô phỏng **rối lượng tử do kết hợp pha trong phát xạ tập thể Dicke lý tưởng**
(coherence-induced entanglement in ideal Dicke superradiance), lấy cảm hứng từ
abstract arXiv:2612.40739 (Stephan Hartmann, nộp 24/12/2026).

> Chỉ đọc abstract. Lab tự dựng mô hình từ đầu, không tái lập chứng minh hay số
> đo gốc của bài báo. Bảng exact dùng `Fraction`; bảng tích phân số ghi rõ
> (float).

## Mô hình

- Cơ sở Dicke đối xứng `|N,k>`, `k` = số kích thích; toán tử nhảy tập thể
  `J_-` với tốc độ `lambda_k = k(N-k+1)` cho `|N,k> -> |N,k-1>` (đơn vị tốc độ
  phát xạ một emitter).
- Chuẩn bị tích kết hợp `|psi_p>^⊗N` (xác suất kích thích `p`, pha 0) so với
  bản **phase-randomized** có cùng quần thể Dicke (cùng cường độ phát xạ)
  nhưng mất mọi kết hợp pha.
- Chỉ cần ba sector ma trận mật độ `d = 0, 1, 2` (quần thể, kết hợp một
  quantum, kết hợp hai quantum) để dựng trạng thái rút gọn hai emitter, tính
  negativity chuyển vị từng phần (partial transpose) và proxy nén spin ngang
  (Wineland), tới `N = 128`. Tích phân RK4 thuần thư viện chuẩn.

## Phát hiện chính

- **Tốc độ tập thể** `lambda_k = k(N-k+1)`, cực đại `floor((N+1)^2/4)`;
  thời gian phân rã trung bình từ đảo ngược hoàn toàn đúng bằng
  `2 H_N/(N+1)` (exact: N=4 là `5/6`, N=8 là `761/1260`), độ lệch chuẩn
  giảm từ 1 (N=1) xuống ≈0,029 (N=64).
- **Cơ chế abstract, exact**: sector kết hợp hai quantum chậm nhất là
  `lambda_2/2 = N-1`, thấp hơn đúng 1 đơn vị so với quần thể kích thích chậm
  nhất `lambda_1 = N` — kết hợp hai quantum sống lâu hơn quần thể cạnh tranh.
- **Bản phase-randomized không bao giờ rối**: negativity cực đại đúng 0 trong
  mọi quét (N=4, 8; p=1/4, 1/2, 3/4); tại t=0 nó nằm đúng trên biên tách
  được `w^2 = P_ee P_gg` (exact), cùng quần thể/cường độ với bản kết hợp.
- **Ba chế độ onset khớp abstract** (float): p<1/2 rối ngay, tăng tuyến tính
  hệ số ≈0,124 tại p=1/4 (≈ `p(1-2p)=1/8`); p=1/2 tăng bậc hai, hệ số
  ≈0,37/0,61/0,86 tại N=4/6/8 (≈`(N-1)/8`); p>1/2 có khoảng tách được —
  onset t≈1,69 (N=4, p=3/4), t≈1,29 (N=8, p=3/4), và p=0,9 chưa onset trong
  cửa sổ t≤8 tại N=8 (gần đảo ngược hoàn toàn onset lùi xa).
- **Đỉnh negativity ~ c/N** (float): `N·peak` hội tụ ≈0,0808 tại p=1/4 và
  ≈0,1177 tại p=1/2 (N=128), thời điểm đỉnh `N·t_peak` ≈1,35 và ≈2,00 —
  khớp xu hướng ~1/N của abstract.
- **Nén spin ngang** (proxy Wineland, float): cực đại 0,57 dB (N=8) →
  1,14 dB (N=128) tại p=1/2, quanh mức ~1 dB abstract nêu.
- **Ngưỡng kết hợp từng phần**: nhân kết hợp ban đầu với `eta` (N=8, p=1/2):
  eta=1/4 đỉnh negativity vẫn 0, eta=1/2 chỉ ≈2,1e-5, eta=3/4 ≈8,8e-4,
  eta=1 là 0,0114 — rối cặp cần kết hợp pha gần như đầy đủ.
- **Chứng nhân X-state không đủ**: `W=|u|-sqrt(P_ee P_gg)` không bao giờ
  dương khi p=1/4 (khớp dấu 0/600 điểm) dù negativity dương — kết hợp một
  quantum `s1, s2` là thiết yếu, không thể bỏ qua như trạng thái X.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 14 test
python3 benchmarks/run_benchmarks.py       # 12 bảng, ~41 giây
```

Thuần thư viện chuẩn Python 3, không phụ thuộc ngoài.

## English summary

Exact-plus-numeric lab for coherence-induced pairwise entanglement in ideal
Dicke superradiance (inspired by the arXiv:2612.40739 abstract only). Exact
Fraction census of collective rates `k(N-k+1)`, full-inversion decay time
`2H_N/(N+1)`, binomial Dicke populations and the phase-randomised twin sitting
exactly on the separability boundary; float RK4 integration of the d=0,1,2
density-matrix sectors giving pair negativity and a Wineland squeezing proxy
up to N=128. Reproduces the abstract's qualitative picture: linear onset
below the equator, quadratic at p=1/2, a separable interval above it, zero
entanglement for the phase-randomised twin, peak negativity ~0.118/N at
p=1/2 and ~1.14 dB squeezing at N=128.

## Giấy phép

MIT — xem `LICENSE`.
