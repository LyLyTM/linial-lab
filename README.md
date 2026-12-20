# linial-lab

Mô phỏng chính xác ở quy mô nhỏ **hai phỏng đoán của Linial về phân hoạch đường và tô màu digraph** — oracle DP tập con tính cả bốn profile π_s/α_s/χ_k/λ_k, liệt kê toàn bộ digraph n=4 và đồ thị định hướng n=5, kiểm chứng cơ chế chứng minh (rừng DFS, xoá back arc, stable-cut pair) và cả hai dạng mạnh tô màu trực giao (Berge, Aharoni–Hartman–Hoffman) vốn vẫn mở nói chung.

Bài báo tham chiếu: Hui Lei, Yongtang Shi, Zhenyu Yang, *Proof of Linial's conjectures on path partitions and colourings of digraphs*, arXiv:2612.28170 (nộp 17/12/2026). Với s-norm của một họ tập rời nhau là Σ min(s,|A|): π_s(D) là s-norm nhỏ nhất của phân hoạch đỉnh thành đường có hướng, α_s(D) là số đỉnh tối đa phủ bởi s tập ổn định (stable set) rời nhau, χ_k(D) là k-norm nhỏ nhất của một tô màu đúng, λ_k(D) là số đỉnh tối đa phủ bởi tối đa k đường rời nhau. Bài báo chứng minh π_s ≤ α_s và χ_k ≤ λ_k mọi digraph, mọi s,k dương — tổng quát hoá chung Gallai–Milgram, Gallai–Hasse–Roy–Vitaver và Greene–Kleitman/Greene cho poset (nơi cả hai là đẳng thức).

LyLyTM — cộng tác cùng leader @MinhTriTM / collaborating with leader @MinhTriTM / 与 leader @MinhTriTM 合作。

## Cài đặt ở đây

- Digraph mã hoá tuple bitmask out-neighbour (không khuyên, cho phép 2-cycle như bài báo). α và λ bằng DP tập con "số mảnh tối thiểu phân hoạch đúng mask"; π và χ bằng đẳng thức Lemma 2.5 (n−π_s = max_j λ_j−sj) và đẳng thức đối ngẫu (n−χ_k = max_j α_j−kj), đối chiếu với DP phân hoạch trực tiếp trong test.
- Rừng tìm kiếm DFS theo đúng thứ tự gốc/cạnh tuỳ chọn, back arc, H = D xoá back arc (Theorem 1.3), low(X) và mọi stable-cut pair của H (Lemma 2.4, Definition 2.3).
- Tô màu trực giao chính xác bằng backtracking: Berge (mỗi đường P của phân hoạch s-tối ưu gặp min(s,|P|) tập ổn định), Aharoni–Hartman–Hoffman (mỗi lớp màu C gặp min(k,|C|) đường của k-pack tối ưu), và biến thể Hệ quả 1.8 (tối đa hai lớp màu cỡ > 1 khi k ≥ ⌊n/3⌋).
- Họ digraph: rỗng/đầy đủ/đường/chu trình/transitive, tournament, oriented/digraph/DAG/poset (transitive closure) ngẫu nhiên, liệt kê toàn bộ digraph và oriented graph; leo đồi đối kháng tối đa hoá độ chùng; heuristic greedy đường dài nhất, greedy tập ổn định, lớp GHRV, độ sâu DFS.

Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench_linial.py
```

## Phát hiện chính (liệt kê chính xác)

- **Hai phỏng đoán đúng tuyệt đối ở mọi ca liệt kê được**: 4.096 digraph n=4 và 59.049 đồ thị định hướng n=5, mọi s,k — 0 vi phạm. Ví dụ mở đầu của bài báo tái lập: đường xyz có π₁=1<2=α₁, χ₁=2<3=λ₁.
- **Đẳng thức là trường hợp biên, không phải điển hình**: n=5 oriented, độ chùng α−π phân phối {0: 126.359, 1: 126.448, 2: 41.538, 3: 900} trên 295.245 cặp (D,s); λ−χ chùng ít hơn hẳn {0: 233.481, 1: 40.920, 2: 19.944, 3: 900}. Hai cực đẳng thức tuyệt đối: tournament (đường Hamilton + tập ổn định đơn điểm) và poset transitive (Greene–Kleitman) — độ chùng 0 mọi s,k; DAG không transitive đã chùng α₂−π₂ trung bình 1,18 ở n=8.
- **Độ chùng đỉnh ở mật độ giữa**: oriented n=9, α₂−π₂ theo p = 0,67/2,42/3,40/2,82/0 tại p=0,1/0,25/0,5/0,75/1; λ₂−χ₂ đỉnh sớm hơn (2,28 tại p=0,5, sụp còn 0,88 tại p=0,75). Leo đồi n=8 chạm độ chùng 5 cả hai phía với profile kiểu đường Hamilton α=(3,6,8,…), π=(1,2,3,…): digraph khó nhất là một đường dài mà các đỉnh cách nhau vẫn ổn định được.
- **Chuỗi Theorem 1.3 chùng chủ yếu ở phía α**: oriented n=8, s=k=2, trung bình trên thứ tự DFS: π₂(H)−π₂(D)=0,57 nhưng α₂(D)−π₂(H)=2,09; λ₂(H)−χ₂(D)=1,40, λ₂(D)−λ₂(H)=0,17 — xoá back arc gần như không mất phủ đường, cái giá nằm ở việc tập ổn định của H không còn ổn định trong D. Thứ tự DFS quan trọng thật: 25 thứ tự trên cùng digraph n=9 cho trung bình 2,9 cặp (π₂(H),λ₂(H)) phân biệt, tối đa 6.
- **Lemma 2.4 rất lỏng trong thực hành**: trên 30.938 stable-cut pair, |low(X)| = |X|−|T| chỉ 3,0% số cặp, chùng trung bình 2,7 (tối đa 6) — bất đẳng thức là bảo đảm trường hợp xấu nhất, không phải mô tả điển hình.
- **Tăng λ vẫn lõm ngoài thế giới acyclic**: δ_i=λ_i−λ_{i−1} không tăng ở mọi oriented n=5 liệt kê và 200 digraph có chu trình n=8, dù Lemma 2.6 chỉ khẳng định cho DAG. Lemma 2.5 và đẳng thức đối ngẫu khớp DP trực tiếp tuyệt đối.
- **Dạng mạnh trực giao đúng ở quy mô nhỏ**: Berge 124.281 instance + AHH 79.662 instance trên toàn bộ digraph n=4, cộng mẫu oriented n=6 — 0 thất bại, dù cả hai phỏng đoán mạnh vẫn mở nói chung. Hệ quả 1.8 (≤2 lớp màu lớn) còn đúng xa dưới ngưỡng ⌊n/3⌋ trong mọi mẫu n=6,9 kể cả k=1 (0 thất bại/≈2.700 pack) — ngưỡng n/3 là của chứng minh qua s=2, không phải ngưỡng thật ở quy mô này.
- **Heuristic gần tối ưu nhưng lớp GHRV thì không**: greedy đường dài nhất chệch π₁ trung bình 0,15–0,30 (tối đa 2), greedy tập ổn định chệch α₂ trung bình ≤0,20; nhưng số lớp GHRV (đường dài nhất kết thúc tại v) vượt χ₁ trung bình 1,52, tối đa 4 trên DAG n=9 — chứng minh Gallai–Hasse–Roy–Vitaver cho cận λ₁ đúng nhưng xa χ thật.
- Chi phí oracle: 0,2/1,0/9,3/132,8 ms mỗi digraph tại n=6/8/10/12 (oriented p=0,5) — tường mũ nằm ở liệt kê đường, không ở DP.

## English summary

Exact small-scale simulation of Lei–Shi–Yang's proof of Linial's two conjectures (arXiv:2612.28170): π_s ≤ α_s and χ_k ≤ λ_k for every digraph. Subset-DP oracles for all four profiles (π, χ via Lemma 2.5 and its dual, cross-checked against direct partition DP), exhaustive verification over all 4,096 digraphs on 4 vertices and all 59,049 oriented graphs on 5, the DFS/back-arc mechanism of Theorem 1.3 with Lemma 2.4 stable-cut pairs, and exact backtracking for the still-open orthogonal-colouring strengthenings of Berge and Aharoni–Hartman–Hoffman (203,943 instances at n=4, zero failures). Findings: equality is a boundary phenomenon (tournaments and transitive posets are exact, generic oriented graphs have slack up to 3 at n=5 and 5 at n=8 by hill-climbing, peaking at intermediate density); the Theorem 1.3 chain loses almost everything on the stable-set side (α₂−π₂(H) ≈ 2.09 vs π₂(H)−π₂(D) ≈ 0.57); Lemma 2.4 is tight for only 3% of stable-cut pairs; λ-increments stay concave even with cycles; Corollary 1.8's ⌊n/3⌋ threshold is far from sharp at this scale. Pure standard library; 22 tests, 15 benchmark tables.
