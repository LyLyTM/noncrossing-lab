# noncrossing-lab

Poset phân hoạch không cắt `NC(W, c) = {w : l_T(w) + l_T(w⁻¹c) = l_T(c)}`
theo thứ tự tuyệt đối (absolute order), census exact ở quy mô nhỏ:
type A (`S_n`, `n ≤ 8`), type B (`n ≤ 5`), type D (`n ≤ 6`) và
dihedral `I2(m)` (`m ≤ 12`), với độ dài phản xạ `l_T` tính bằng BFS
trên đồ thị Cayley sinh bởi mọi phản xạ.

**English summary.** Exact census of noncrossing partition posets
`[e, c]` in absolute order, self-formalised from the abstract of
Delucchi–Paolini–Salvetti (arXiv:2612.40815). In type A, `|NC(n)|`
is Catalan, ranks are Narayana, cover edges number `C(2n, n-2)`,
maximal chains number `n^(n-2)` (Cayley's tree count), and
`mu(e, c) = (-1)^(n-1) Catalan(n-1)`, with the product formula
`mu(e, w) = prod_B (-1)^(|B|-1) Catalan(|B|-1)` over cycle blocks.
Meet in `NC(n)` always agrees with meet in the partition lattice
(0 differing pairs through `n = 7`), while join differs on
2 / 50 / 902 / 14434 of all pairs at `n = 4..7`, with join rank gap
at most 2. Interval sizes factor as products of Catalan numbers of
block sizes, for `[e, w]`, `[w, c]` (via the Kreweras complement)
and for `[e, top]` with arbitrary top by cycle type. The Kreweras
complement is order-reversing, fixed-point-free, and squares to
conjugation by `c⁻¹`; rotation by `c` fixes only `e` and `c` when
`n` is prime. The order complex of the proper part (a lab proxy,
not the paper's interval complex) has reduced homology of a wedge
of `Catalan(n-1)` spheres in dimension `n-3` and zero elsewhere
(`n ≤ 6`, over `F_1000003`). Types B, D and `I2(m)` match the
Coxeter–Catalan product `prod (d_i + h)/d_i` exactly
(`C(2n, n)`, `C(2n, n) - C(2n-2, n-1)`, `m + 2`), with symmetric
rank distributions. Ablations: the weak-order interval `[e, c]`
has only `n` elements against Catalan-many in absolute order, and
crossing partitions (Bell minus Catalan) already outnumber
noncrossing ones from `n = 7`. Pure standard library; 24 unit
tests; benchmark of 10 tables in about 38 seconds.

## Nguồn và phạm vi

- Bài báo: Emanuele Delucchi, Giovanni Paolini, Mario Salvetti,
  *The topology of dual structures on Artin groups*,
  arXiv:2612.40815 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.40815
- Chỉ đọc abstract của bài báo trên. Abstract khẳng định: tồn tại
  tương đương đồng luân giữa interval complex của poset phân hoạch
  không cắt và orbit configuration space tương ứng, với mọi nhóm
  Coxeter và phần tử Coxeter cố định; hệ quả là đẳng cấu giữa nhóm
  Artin chuẩn và đối ngẫu trong tổng quát đầy đủ (khẳng định tác
  giả).
- Lab này **không** tái lập interval complex, orbit configuration
  space, tương đương đồng luân hay đẳng cấu Artin của bài báo —
  các định nghĩa đó cần toàn văn. Nó tự hình thức hoá từ nguyên lý
  đầu tiên poset hữu hạn nền: khoảng thứ tự tuyệt đối `[e, c]`
  với `l_T` là độ dài phản xạ (type A: `l_T(w) = n - #chu trình`;
  type B/D/I2: BFS trên đồ thị Cayley sinh bởi mọi phản xạ), rồi
  census exact cấu trúc poset/lưới/đồng điều của nó. Order complex
  của phần proper là vật thay thế của lab để đo topology của
  poset, không phải interval complex của bài báo. Các công thức
  dạng đóng dưới đây là công thức của lab đối chiếu khớp census
  exact (nhiều công thức là kết quả cổ điển của lý thuyết phân
  hoạch không cắt), không phải định lý của bài báo.

## Phát hiện chính (census exact)

1. **Type A**: `|NC(n)| = Catalan(n)` (1430 tại `n=8`), phân phối
   hạng là số Narayana `(1/n)C(n,k)C(n,k+1)`, đối xứng; số cạnh
   phủ `= C(2n, n-2)` (8008 tại `n=8`); số maximal chain
   `= n^(n-2)` — đúng số cây Cayley (262144 tại `n=8`), tức số
   cách phân tích `c` thành `n-1` transposition tối thiểu.
2. **Möbius**: `mu(e, c) = (-1)^(n-1) Catalan(n-1)`; tổng quát
   `mu(e, w) = prod_B (-1)^(|B|-1) Catalan(|B|-1)` theo khối chu
   trình của `w`, khớp mọi `w`, `n ≤ 7`.
3. **Lưới**: meet trong `NC(n)` **không bao giờ** khác meet trong
   lưới phân hoạch `Pi_n` (0 cặp lệch tới `n=7`, 184041 cặp),
   trong khi join lệch 2/50/902/14434 cặp tại `n=4..7`; hạng join
   NC vượt hạng join `Pi_n` tối đa 2 (gap 2 xuất hiện từ `n=6`,
   6 cặp). Tính không cắt chỉ chịu lực ở phía join.
4. **Khoảng phân tích**: `|[e, w]| = prod Catalan(|B|)`,
   `|[w, c]| = prod Catalan(|B'|)` với `B'` khối của phần bù
   Kreweras `K(w) = w⁻¹c`, 0 lỗi tới `n=8`. Với đỉnh tùy ý,
   `|[e, top]|` chỉ phụ thuộc kiểu chu trình và bằng tích Catalan
   cỡ khối (n=6: kiểu `(3,3)` cho 25, `(2,2,2)` cho 8, `(6,)`
   cho 132 lớn nhất).
5. **Kreweras và quay**: `K` đảo thứ tự, `rank K(w) = n-1-rank w`,
   không điểm cố định nào (mọi `n ≤ 8`), `K²` là liên hợp bởi
   `c⁻¹`. Tác động quay liên hợp bởi `c`: `n` nguyên tố thì chỉ
   `e, c` cố định, còn lại quỹ đạo cỡ `n` (n=7: 63 quỹ đạo);
   `n=8`: 190 quỹ đạo, cỡ 1/2/4/8 = 2/2/16/170.
6. **Topology của poset (proxy)**: order complex của phần proper
   có đồng điều rút gọn chỉ ở chiều `n-3`, hạng `Catalan(n-1)`
   (n=6: f-vector 130/1035/2160/1296, Betti 42 ở chiều 3), tức
   kiểu wedge của `Catalan(n-1)` mặt cầu; đặc trưng Euler
   `1 + (-1)^(n-1) Catalan(n-1)`. Đây là topology của poset,
   không phải khẳng định interval complex của bài báo.
7. **Type khác**: B_n cho `C(2n, n)` (252 tại n=5), D_n cho
   `C(2n, n) - C(2n-2, n-1)` (672 tại n=6), `I2(m)` cho `m+2`;
   cả ba khớp công thức Coxeter–Catalan `prod (d_i+h)/d_i` với
   bậc `d_i` và số Coxeter `h` chuẩn, hạng đối xứng, `l_T(c)`
   bằng hạng của nhóm (2 với `I2`).
8. **Nguyên tử đối ngẫu**: nguyên tử của `NC(n)` là mọi
   transposition (`C(n,2)` cái); hai nguyên tử khác nhau luôn có
   lcm hạng 2; cặp có thứ tự giao hoán (rời nhau) 90 và cặp thỏa
   quan hệ braid đối ngẫu `tst = sts` (chung một điểm) 120 tại
   n=6 — hai họ quan hệ của monoid Artin đối ngẫu hiện rõ ở mức
   nguyên tử.
9. **Ablation**: khoảng weak order `[e, c]` chỉ có đúng `n` phần
   tử so với Catalan ở thứ tự tuyệt đối — thứ tự tuyệt đối chịu
   toàn bộ cấu trúc; bỏ chặn `c` thì phân phối `l_T` trên `S_n`
   là số Stirling loại một không dấu; phân hoạch cắt
   (Bell − Catalan: 0,0,1,10,71,448,2710) vượt phân hoạch không
   cắt từ `n=7`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 24 test
python3 -m benchmarks.bench                # 10 bảng census, ~38 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Giới hạn và hướng tiếp

- Chưa đọc toàn văn: định nghĩa interval complex/orbit
  configuration và chứng minh tương đương đồng luân/đẳng cấu
  Artin chưa đối chiếu.
- Census type A dừng ở `n=8` (liệt kê `S_n`), đồng điều dừng ở
  `n=6`; type B/D dừng ở `n=5/6` (BFS trên toàn nhóm).
- Hướng tiếp: đọc toàn văn dựng interval complex đúng nghĩa so
  với order complex; sinh `NC(n)` đệ quy tới `n=10-12` không qua
  `S_n`; đồng điều `n=7` bằng rank thưa song song; type H3/F4
  qua ma trận phản xạ exact trên `Z[phi]`/`Z[sqrt2]`; monoid đối
  ngẫu: kiểm tra trình bày nguyên tử + quan hệ braid/giao hoán
  có đủ cho phân tích Garside của `c` ở `n` nhỏ hay không.
