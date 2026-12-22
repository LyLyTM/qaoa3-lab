# qaoa3-lab

Mô phỏng chính xác quy mô nhỏ **thêm và xoá lớp QAOA thứ ba cho MaxCut
trên đồ thị cubic**: lớp thứ ba mua được bao nhiêu tỉ lệ cắt kỳ vọng,
gắn thêm vào mạch 2 lớp tối ưu (không chỉnh lại góc cũ) thì được bao
nhiêu, và xoá lớp thứ ba đi thì phải sửa mấy góc để lấy lại điểm.

Nguồn cảm hứng: Zhaoyang Song, Wei Zhang, Ji Cao, Xuexi Yi, Hong-Fu
Wang, *Adding and removing a third QAOA layer for MaxCut on cubic
graphs*, arXiv:2612.34260 (nộp 21/12/2026). Chỉ đọc abstract; mô hình
dưới đây là **tái dựng tường minh**, không tuyên bố tái lập chứng minh
của tác giả. Số của abstract — đồ thị 14 đỉnh duy nhất đạt mức tăng tối
thiểu khoảng 2,44 điểm phần trăm; girth ≥ 8 gắn thêm lớp vào mạch 2 lớp
tối ưu không tới được 78%, trong khi bốn mạch khác đi từ 71,5% lên đúng
78% và sau khi xoá lớp cuối cần sửa lần lượt 1, 2, 3, 4 góc để đạt 75%;
giả thuyết góc cố định ở độ sâu ba — được đối chiếu định lượng ở các
mục dưới.

## Mô hình tái dựng

Đồ thị cubic liên thông, trọng số cạnh 1, `n = 6..14`. Hamiltonian chi
phí `C = Σ (1 − Z_u Z_v)/2` (kích thước cắt), trạng thái QAOA
`∏_{l=1..p} e^{−iβ_l ΣX_i} e^{−iγ_l C} |+⟩^n`. Đại lượng mục tiêu
`F = ⟨C⟩/|E|` là **tỉ lệ cắt kỳ vọng** (như các mốc 78%, 71,5%, 75%
của abstract), không phải tỉ số so MaxCut. Toàn bộ là statevector đầy
đủ, không lấy mẫu; góc là số siêu việt nên giá trị là float, riêng
`p = 1` có dạng đóng chính xác dùng làm oracle kiểm chứng code.
Tối ưu góc bằng Nelder–Mead đa khởi điểm xác định (góc ấm từ Petersen
+ khởi điểm ngẫu nhiên có seed); `F2*`, `F3*` là giá trị tốt nhất tìm
được — cận dưới của tối ưu thật, chặt ở độ chính xác in ra với đồ thị
nhỏ (đã đối chiếu thêm khởi điểm khi phát triển). Thư viện chuẩn thuần.

## Phát hiện chính

1. **`p = 1` có dạng đóng, tam giác là hình phạt thuần.** Khai triển
   Pauli cho cạnh có `t` đỉnh kề chung:
   `⟨C_e⟩ = 1/2 + (1/2) sin4β sinγ cos²γ − (t/2) sin²2β sin²γ cos²γ`
   (khớp statevector tới 1e-15 trên mọi đồ thị kiểm tra). Không tam
   giác: mọi đồ thị cubic cho cùng `F1* = 1/2 + 1/(3√3) ≈ 0,6925` tại
   `γ = arcsin(1/√3)`, `β = π/8`. Tại đúng góc tối ưu đó, cạnh trong
   một tam giác chỉ còn `0,6369` (phạt đúng `1/18`), trong hai tam giác `0,5813` — hạng
   phạt lớn nhất đúng tại `β = π/8` mà hạng chính muốn. Prism6 (trung
   bình `t = 2/3`) tối ưu lại góc được `F1* = 0,6599`, GP(6,2)
   (`t` trung bình `1/3`) được `0,6751`.

2. **Gain lớp thứ ba phụ thuộc cấu trúc, không phải kích thước.**
   Bảng đồ thị named (`F2* → F3*`, gain): K3,3 `0,8911 → 0,9842`
   (+9,31 điểm), cube8 `0,8079 → 0,9460` (+13,81), Heawood14
   `0,7559 → 0,8495` (+9,36) — ba đồ thị hai phía gain lớn nhất;
   Petersen10 `0,7404 → 0,7816` (+4,12), GP(7,2) `0,7480 → 0,7779`
   (+3,00), prism6 `0,7337 → 0,7642` (+3,06), Wagner8 `0,7707 →
   0,8049` (+3,42). Census 16 đồ thị cubic ngẫu nhiên `n = 10`: gain
   nhỏ nhất 2,65 điểm, trung vị 4,29, lớn nhất 8,62 (đồ thị maxcut
   15/15, tức hai phía). Gain nhỏ nhất quan sát được ở `n = 10` đã
   gần mốc 2,44 điểm của abstract cho `n = 14`.

3. **Gắn thêm lớp ≠ tối ưu lại: phần lớn gain nằm ở việc chỉnh lại góc
   cũ.** Tối ưu chỉ hai góc mới trên mạch 2 lớp tối ưu: cube8 chỉ được
   +1,41 điểm so +13,81 khi tối ưu toàn bộ (10% gain), K3,3 +2,38 so
   +9,31 (26%), Petersen +3,16 so +4,12 (77%), prism6 +2,40 so +3,06
   (78%). Đồ thị hai phía — nơi lớp thứ ba đáng giá nhất — lại là nơi
   gắn-thêm-thuần tuý kém nhất, khớp định tính cảnh báo girth ≥ 8 của
   abstract: mạch 2 lớp tối ưu là điểm khởi đầu tệ cho lớp thứ ba.
   Điểm trung gian sau 2 lớp của mạch 3 lớp tối ưu cũng thấp hơn
   `F2*` rõ rệt (cube8: 0,6932 so 0,8079; K3,3: 0,8194 so 0,8911) —
   mạch 3 lớp tối ưu không chứa mạch 2 lớp tối ưu làm tiền tố.

4. **Xoá lớp thứ ba: sửa một góc lấy lại phần lớn.** Cắt mạch 3 lớp
   tối ưu còn 2 lớp rồi tối ưu lại `k` trong 4 góc còn lại. Petersen:
   `k=0` 0,7322, `k=1` 0,7363, `k=2` 0,7396, `k=3` 0,7403, `k=4`
   0,7404 = `F2*`; góc đơn lẻ tốt nhất luôn là `β₂` (góc mixer cuối).
   Cube8 dốc hơn: 0,6932 → 0,7848 (`k=1`, chỉ `β₂`) → 0,7981 →
   0,804 → 0,8079. Một góc sửa được 50–80% khoảng hụt do xoá lớp;
   nhưng không `k < 4` nào chạm đúng `F2*` ở độ chính xác in ra —
   dạng thu nhỏ của hiện tượng "cần sửa 1, 2, 3, 4 góc" trong
   abstract, với ngưỡng ở đây là `F2*` thay vì 75%.

5. **Góc cố định chuyển giao tốt, nhưng trần 78% là thật.** Góc 3 lớp
   tối ưu của Petersen dùng nguyên xi cho 9 đồ thị named cho
   `F ∈ [0,7561, 0,7900]` — mọi đồ thị đều trên 75% mà không tối ưu
   riêng, ủng hộ định tính giả thuyết góc cố định; nhưng không đồ thị
   nào chạm 78% trừ chính Petersen (0,7816) và Wagner8 (0,7900), dù
   tối ưu riêng đưa cube8/Heawood/K3,3 lên 0,85–0,98. Quét 40 đồ thị
   cubic ngẫu nhiên `n = 14` bằng góc cố định: gain `F3 − F2` nhỏ
   nhất 2,18 điểm, trung vị 3,22 — cùng thang với mốc tối thiểu 2,44
   điểm của abstract, và đồ thị gain nhỏ nhất là đồ thị mà `F2` cố
   định đã cao sẵn (0,7610), không phải đồ thị yếu. Nhưng tối ưu riêng
   đồ thị đó (seed 2035) cho `F2* = 0,7743`, `F3* = 0,8282`, gain thật
   5,38 điểm và append-only chỉ 1,44 điểm — thứ hạng gain theo góc cố
   định không phải thứ hạng gain tối ưu; đồ thị gain tối thiểu thật
   của abstract không lộ diện qua quét góc cố định đơn thuần.

6. **Kỳ vọng thấp nhưng lấy mẫu trúng maxcut cao.** Tại tối ưu `p = 3`
   của Petersen, `F3* = 0,7816` (maxcut/m = 0,80) nhưng xác suất đo
   được đúng maxcut là **84,4%**, `P(cut ≥ 11) = 94,9%`, độ lệch
   chuẩn kích thước cắt 0,83 cạnh. Phân phối dồn gần hết vào hai ô
   trên cùng; một shot duy nhất đã cho đáp án tối ưu với xác suất
   0,84 — kỳ vọng là đại lượng bi quan hơn trải nghiệm lấy mẫu.

7. **Cảnh quan góc: nhiều cực trị cục bộ nhưng lưu vực tốt rộng.**
   16 khởi điểm ngẫu nhiên cho Petersen `p = 3`: 11/16 chạm trong
   0,001 của tối ưu 0,7816, trung vị bằng tối ưu, tệ nhất 0,7410
   (vẫn trên `F2*`). Đồ thị hai phía nằm ở lưu vực góc khác hẳn: Heawood khởi điểm từ góc Petersen chỉ tới 0,7854 so 0,8495 khi thêm khởi điểm kiểu hai phía (γ tăng dần, β giảm dần). Nhiễu góc Gaussian `σ = 0,01` rad làm mất trung
   bình 0,0007 tỉ lệ cắt, `σ = 0,03` mất 0,0041, `σ = 0,1` mất
   0,038 — độ bền bậc hai quanh tối ưu, sụp nhanh khi `σ` tới 0,1.

## Chạy

```bash
python3 -m unittest discover -s tests   # 14 test
python3 benchmarks/benchmark.py         # 9 bảng, vài phút
```

## English summary

Exact statevector simulation of adding/removing a third QAOA layer for
MaxCut on cubic graphs (n=6..14), reconstructing the setting of
arXiv:2612.34260 from its abstract. Closed form at p=1 with an exact
triangle penalty; third-layer gains from 2.7 to 13.8 percentage points
depending on bipartiteness; appending a layer to the optimal two-layer
circuit captures only 10-78% of the full gain; after deleting the third
layer, changing the single last mixer angle recovers most of the loss;
fixed Petersen angles keep every named graph above 75.6%; at the
Petersen p=3 optimum a single shot hits MaxCut with probability 84.4%.

## Việc tiếp theo (v0.2)

- Đọc toàn văn đối chiếu đồ thị 14 đỉnh gain tối thiểu và bốn mạch
  71,5% → 78% (girth ≥ 8 cần đồ thị ≥ 30 đỉnh — ngoài tầm statevector,
  phải dùng light-cone cây).
- Liệt kê toàn bộ đồ thị cubic liên thông `n ≤ 12` bằng sinh đồ thị
  canonical để tìm gain tối thiểu chính xác từng `n`.
- Kỳ vọng cạnh theo light-cone cho girth lớn: cây cubic vô hạn
  `p = 2, 3` bằng co tensor, kiểm tra trần 78% khi gắn thêm lớp.
- Góc cố định tối ưu hoá trường hợp xấu nhất trên census thay vì góc
  của một đồ thị; nhiễu khử phân cực trên từng lớp.
