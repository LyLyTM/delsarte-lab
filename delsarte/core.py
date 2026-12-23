"""Cận LP Delsarte cho mã nhị phân A2(n, 6), số học hữu tỉ chính xác.

Tái dựng tường minh từ abstract arXiv:2612.34344 (Xing Liu, nộp
21/12/2026). Chỉ đọc abstract, không đọc toàn văn, nên định nghĩa dưới
đây là bản tái dựng của lab, không phải nguyên văn bài báo:

  R_n = 1 + max sum_{i} x_i
  với i chẵn, 6 <= i <= n (x_i = số từ mã trung bình ở khoảng cách i
  tính từ một từ mã; x_0 = 1),
  ràng buộc MacWilliams/Delsarte:  C(n,k) + sum_i K_k(i) x_i >= 0
  với mọi k = 0..n (K_k là đa thức Krawtchouk),
  x_i >= 0, và ràng buộc đóng gói x_{n-2} + x_n <= 1.

Abstract khẳng định A2(n,6) <= floor(R_n) - 1 với mọi n chẵn >= 18,
R_n bằng cận Roos--de Vroedt, và chứng chỉ chính xác
A2(24,6) <= 24096, A2(26,6) <= 84236, A2(28,6) <= 291230, cùng
local packing cải thiện floor(R_n) tại đúng 21/154 độ dài chẵn
18..324 (ví dụ A2(36,6) <= 48152788). Lab giải LP trên bằng simplex
hữu tỉ chính xác (Fraction, quy tắc Bland), trích chứng chỉ đối ngẫu,
và đối chiếu các mốc đó. Thư viện chuẩn thuần.
"""

from fractions import Fraction
import itertools
import math
import random


def krawtchouk(k, i, n):
    """K_k(i) = sum_j (-1)^j C(i,j) C(n-i,k-j), số nguyên chính xác."""
    total = 0
    for j in range(max(0, k - (n - i)), min(k, i) + 1):
        term = math.comb(i, j) * math.comb(n - i, k - j)
        total += -term if j % 2 else term
    return total


def _simplex_max(c, rows, rhs):
    """max c.x với rows.x <= rhs, x >= 0, rhs >= 0. Fraction + Bland.

    Trả (giá trị tối ưu, x, dual y theo từng hàng, số vòng lặp).
    Hàng đối ngẫu đọc từ hệ số biến slack trong hàng mục tiêu cuối.
    """
    m = len(rows)
    nv = len(c)
    tab = [
        list(rows[r])
        + [Fraction(1 if j == r else 0) for j in range(m)]
        + [rhs[r]]
        for r in range(m)
    ]
    obj = [-Fraction(v) for v in c] + [Fraction(0)] * m + [Fraction(0)]
    basis = [nv + r for r in range(m)]
    iters = 0
    while True:
        col = None
        for j in range(nv + m):
            if obj[j] < 0:
                col = j
                break
        if col is None:
            break
        piv = None
        best = None
        for r in range(m):
            a = tab[r][col]
            if a > 0:
                ratio = tab[r][-1] / a
                if (
                    best is None
                    or ratio < best
                    or (ratio == best and basis[r] < basis[piv])
                ):
                    best = ratio
                    piv = r
        if piv is None:
            raise ValueError("LP không bị chặn")
        pv = tab[piv][col]
        tab[piv] = [v / pv for v in tab[piv]]
        for r in range(m):
            if r != piv and tab[r][col] != 0:
                f = tab[r][col]
                tab[r] = [a - f * b for a, b in zip(tab[r], tab[piv])]
        if obj[col] != 0:
            f = obj[col]
            obj = [a - f * b for a, b in zip(obj, tab[piv])]
        basis[piv] = col
        iters += 1
    x = [Fraction(0)] * nv
    for r in range(m):
        if basis[r] < nv:
            x[basis[r]] = tab[r][-1]
    dual = obj[nv : nv + m]
    return obj[-1], x, dual, iters


def solve_delsarte(n, d=6, even=True, packing=True, drop_k=(), bk_lower=None):
    """Giải LP Delsarte tái dựng ở đầu file, chính xác tuyệt đối.

    even=True: chỉ biến x_i với i chẵn (khi đó ràng buộc k và n-k
    trùng nhau vì K_{n-k}(i) = K_k(i) với i chẵn, nên chỉ cần
    k <= n/2). even=False: mọi i >= d, mọi k.
    packing=True: thêm x_{n-2} + x_n <= 1 (chỉ có nghĩa khi n-2 >= d
    và cả hai chỉ số thuộc tập biến; nếu không, hàng bị bỏ qua).
    bk_lower: dict k -> cận dưới cho B_k = C(n,k) + sum_i K_k(i) x_i,
    cài bằng cách trừ vào vế phải.
    Trả dict: R (= 1 + tổng x_i), x theo i, dual y theo k, z (giá
    bóng của ràng buộc đóng gói, None nếu không có), iters.
    """
    if even:
        dists = [i for i in range(d, n + 1) if i % 2 == 0]
        ks = [k for k in range(0, n // 2 + 1) if k not in drop_k]
    else:
        dists = list(range(d, n + 1))
        ks = [k for k in range(0, n + 1) if k not in drop_k]
    rows = []
    rhs = []
    for k in ks:
        rows.append([Fraction(-krawtchouk(k, i, n)) for i in dists])
        shift = Fraction(0)
        if bk_lower and k in bk_lower:
            shift = Fraction(bk_lower[k])
        rhs.append(Fraction(math.comb(n, k)) - shift)
    has_packing = packing and (n - 2) in dists and n in dists
    if has_packing:
        rows.append(
            [Fraction(1 if i in (n - 2, n) else 0) for i in dists]
        )
        rhs.append(Fraction(1))
    value, xs, dual, iters = _simplex_max(
        [Fraction(1)] * len(dists), rows, rhs
    )
    return {
        "R": 1 + value,
        "x": dict(zip(dists, xs)),
        "dual": dict(zip(ks, dual[: len(ks)])),
        "z": dual[len(ks)] if has_packing else None,
        "iters": iters,
        "dists": dists,
        "ks": ks,
    }


def dual_polynomial(n, dual):
    """f(i) = sum_k y_k K_k(i) cho i = 0..n, Fraction chính xác."""
    return {
        i: sum(y * krawtchouk(k, i, n) for k, y in dual.items())
        for i in range(n + 1)
    }


def verify_certificate(n, sol, d=6):
    """Kiểm chứng chứng chỉ đối ngẫu của một nghiệm LP.

    Với f(i) = sum_k y_k K_k(i), điều kiện đối ngẫu là y_k >= 0,
    z >= 0, -f(i) >= 1 với mọi i chẵn trong [d, n] trừ i thuộc
    {n-2, n} nơi -f(i) >= 1 - z, và f(0) + z = R - 1 (mục tiêu
    đối ngẫu bằng tổng x_i tối ưu). Trả dict các kiểm tra bool + f.
    """
    f = dual_polynomial(n, sol["dual"])
    z = sol["z"] if sol["z"] is not None else Fraction(0)
    checks = {
        "y_nonneg": all(y >= 0 for y in sol["dual"].values()),
        "z_nonneg": z >= 0,
        "f_ge_1": all(
            -f[i] >= (1 - z if i in (n - 2, n) else 1)
            for i in range(d, n + 1)
            if i % 2 == 0
        ),
        "objective": f[0] + z == sol["R"] - 1,
        "primal_feasible": all(v >= 0 for v in sol["x"].values())
        and all(
            math.comb(n, k)
            + sum(krawtchouk(k, i, n) * v for i, v in sol["x"].items())
            >= 0
            for k in range(n + 1)
        ),
        "complementary": all(
            v == 0
            or -f[i] == (1 - z if i in (n - 2, n) else 1)
            for i, v in sol["x"].items()
        ),
    }
    checks["all"] = all(checks.values())
    return checks, f


def hamming_bound(n, d=6):
    """Cận đóng gói cầu: 2^n / V(n, floor((d-1)/2)), Fraction."""
    e = (d - 1) // 2
    vol = sum(math.comb(n, i) for i in range(e + 1))
    return Fraction(2**n, vol)


def gv_lower(n, d=6):
    """Cận dưới Gilbert--Varshamov: ceil(2^n / V(n, d-1))."""
    vol = sum(math.comb(n, i) for i in range(d))
    return -(-(2**n) // vol)


def singleton_bound(n, d=6):
    return 2 ** (n - d + 1)


def constant_weight_cap(n, w, d=6):
    """Cận Johnson đệ quy cho A(n, d, w).

    A(n,d,w) <= floor(n/w * A(n-1,d,w-1)); cơ sở: w < d/2 thì tối đa
    1 từ, w = d/2 thì các hỗ trợ rời nhau nên tối đa floor(n/w).
    """
    if w < d / 2:
        return 1
    if 2 * w == d:
        return n // w
    return (n * constant_weight_cap(n - 1, w - 1, d)) // w


def exact_code_size(n, d=6):
    """A2(n, d) chính xác bằng clique tối đa B&B (n nhỏ, <= 12).

    Tịnh tiến được nên cố định từ 0; ứng viên là các từ trọng lượng
    >= d, cạnh nối hai từ khoảng cách >= d. Tô màu tham lam cho cận
    trên kiểu Tomita.
    """
    cand = [w for w in range(1 << n) if w.bit_count() >= d]
    adj = {
        w: {v for v in cand if v != w and (w ^ v).bit_count() >= d}
        for w in cand
    }
    best = [0]

    def color_sort(vertices):
        order, colors = [], []
        uncolored = list(vertices)
        color = 0
        while uncolored:
            color += 1
            avail = []
            for v in uncolored:
                if all(v not in adj[u] for u in avail):
                    avail.append(v)
            for v in avail:
                order.append(v)
                colors.append(color)
                uncolored.remove(v)
        return order, colors

    def expand(depth, vertices):
        order, colors = color_sort(vertices)
        for idx in range(len(order) - 1, -1, -1):
            if depth + colors[idx] <= best[0]:
                return
            v = order[idx]
            expand(depth + 1, [u for u in order[:idx] if u in adj[v]])
            if depth + 1 > best[0]:
                best[0] = depth + 1

    expand(0, cand)
    return best[0] + 1  # cộng từ 0


def greedy_code(n, d=6, seed=0, restarts=20):
    """Mã tham lam ngẫu nhiên có hạt giống: cận dưới xây dựng được."""
    rng = random.Random(seed)
    best = []
    words = list(range(1 << n)) if n <= 20 else None
    for _ in range(restarts):
        if words is not None:
            order = words[:]
            rng.shuffle(order)
        else:
            order = [rng.getrandbits(n) for _ in range(200000)]
        code = []
        for w in order:
            if all((w ^ c).bit_count() >= d for c in code):
                code.append(w)
        if len(code) > len(best):
            best = code
    return best


def distance_distribution(code):
    """x_i = số cặp có thứ tự ở khoảng cách i chia cho |code|."""
    m = len(code)
    counts = {}
    for a in code:
        for b in code:
            dist = (a ^ b).bit_count()
            counts[dist] = counts.get(dist, 0) + 1
    return {i: Fraction(c, m) for i, c in sorted(counts.items())}


def macwilliams_b(code, n):
    """B_k = sum_i K_k(i) x_i; T_k = |code| * B_k = sum_{wt(u)=k} S_u^2.

    B_k >= 0 nhưng nói chung không nguyên; T_k là số nguyên và
    T_k đồng dư C(n,k) * M^2 theo mod 8 khi M lẻ (mỗi S_u lẻ nên
    S_u^2 đồng dư 1 mod 8), chia hết cho 4 khi M chẵn.
    """
    x = distance_distribution(code)
    return {
        k: sum(krawtchouk(k, i, n) * v for i, v in x.items())
        for k in range(n + 1)
    }


def golay_code():
    """Mã Golay mở rộng [24,12,8] qua mã QR độ dài 23 + bit chẵn lẻ.

    GF(2^11) với đa thức x^11 + x^2 + 1; beta = alpha^89 có cấp 23;
    đa thức sinh là tích (x + beta^r) trên các thặng dư bậc hai r
    mod 23. Kiểm chứng bằng phân phối trọng lượng trong test.
    """
    mod = 0b100000000101

    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            if a >> 11:
                a ^= mod
            b >>= 1
        return r

    beta = 1
    for _ in range(89):
        beta = mul(beta, 2)
    residues = sorted({(i * i) % 23 for i in range(1, 23)})
    g = [1]
    for r in residues:
        br = 1
        for _ in range(r):
            br = mul(br, beta)
        ng = [0] * (len(g) + 1)
        for i, c in enumerate(g):
            ng[i] ^= mul(c, br)
            ng[i + 1] ^= c
        g = ng
    if any(c not in (0, 1) for c in g):
        raise ValueError("đa thức sinh QR không nhị phân")
    words = []
    for m in range(4096):
        cw = 0
        for i in range(12):
            if (m >> i) & 1:
                for j, c in enumerate(g):
                    if c:
                        cw ^= 1 << (i + j)
        if cw.bit_count() % 2:
            cw |= 1 << 23
        words.append(cw)
    return words


def all_pairs_min_distance(code):
    return min(
        (a ^ b).bit_count() for a, b in itertools.combinations(code, 2)
    )
