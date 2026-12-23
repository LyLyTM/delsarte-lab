import math
import unittest
from fractions import Fraction

from delsarte.core import (
    all_pairs_min_distance,
    constant_weight_cap,
    distance_distribution,
    exact_code_size,
    golay_code,
    greedy_code,
    gv_lower,
    hamming_bound,
    krawtchouk,
    macwilliams_b,
    singleton_bound,
    solve_delsarte,
    verify_certificate,
)


class TestKrawtchouk(unittest.TestCase):
    def test_values(self):
        self.assertEqual(krawtchouk(0, 5, 12), 1)
        self.assertEqual(krawtchouk(1, 5, 12), 2)
        self.assertEqual(krawtchouk(12, 5, 12), -1)  # K_n(i) = (-1)^i
        self.assertEqual(krawtchouk(3, 0, 12), math.comb(12, 3))

    def test_orthogonality(self):
        n = 14
        for k in range(n + 1):
            for j in range(n + 1):
                s = sum(
                    math.comb(n, i) * krawtchouk(k, i, n) * krawtchouk(j, i, n)
                    for i in range(n + 1)
                )
                expect = (2**n) * math.comb(n, k) if k == j else 0
                self.assertEqual(s, expect)

    def test_symmetry_even(self):
        # K_{n-k}(i) = (-1)^i K_k(i); i chẵn thì hai ràng buộc trùng nhau.
        for n, k, i in [(24, 3, 8), (26, 5, 10), (28, 7, 6)]:
            self.assertEqual(krawtchouk(n - k, i, n), krawtchouk(k, i, n))
            self.assertEqual(krawtchouk(n - k, i + 1, n), -krawtchouk(k, i + 1, n))


class TestLP(unittest.TestCase):
    def test_small_exact_values(self):
        # LP chặt ở các độ dài nhỏ: R bằng kích thước mã tối ưu đã biết
        # qua xây dựng/vét cạn trong lab (n=16 là Nordstrom--Robinson).
        expect = {10: 6, 12: 24, 14: 64, 16: 256}
        for n, r in expect.items():
            self.assertEqual(solve_delsarte(n)["R"], Fraction(r))

    def test_certificate_lengths(self):
        # Giá trị R_n chính xác tại các độ dài abstract nêu chứng chỉ.
        self.assertEqual(solve_delsarte(24)["R"], Fraction(843776, 35))
        self.assertEqual(solve_delsarte(26)["R"], Fraction(589824, 7))
        self.assertEqual(solve_delsarte(28)["R"], Fraction(2621440, 9))
        self.assertEqual(solve_delsarte(36)["R"], Fraction(2**29, 11))

    def test_floor_minus_one_vs_certificates(self):
        # Chứng chỉ của abstract mạnh hơn floor(R_n)-1: phần chênh là
        # đóng góp ngoài LP thuần (local packing / hạt nhân nguyên).
        certs = {24: 24096, 26: 84236, 28: 291230}
        gaps = {}
        for n, cert in certs.items():
            r = solve_delsarte(n)["R"]
            gaps[n] = (r.numerator // r.denominator - 1) - cert
        self.assertEqual(gaps, {24: 10, 26: 23, 28: 40})

    def test_dual_certificates_verify(self):
        for n in (18, 22, 24, 26, 28, 36):
            sol = solve_delsarte(n)
            checks, _ = verify_certificate(n, sol)
            self.assertTrue(checks["all"], (n, checks))

    def test_packing_constraint_pattern(self):
        # Ràng buộc x_{n-2}+x_n<=1 chỉ cắn ở một số độ dài.
        gains = {}
        for n in range(18, 41, 2):
            gains[n] = solve_delsarte(n, packing=False)["R"] - solve_delsarte(n)["R"]
        binding = [n for n, g in gains.items() if g > 0]
        self.assertEqual(binding, [22, 26, 30, 34, 40])
        for n in (24, 28, 32, 36, 38):
            self.assertEqual(gains[n], 0)

    def test_even_restriction_free(self):
        # Bỏ giới hạn khoảng cách chẵn (không đóng gói) không đổi tối ưu
        # ở các độ dài đã kiểm: giới hạn chẵn là miễn phí tại mức LP.
        for n in (18, 20, 22, 24, 26, 28, 30):
            even = solve_delsarte(n, packing=False)["R"]
            full = solve_delsarte(n, packing=False, even=False)["R"]
            self.assertEqual(even, full)

    def test_fractional_parts(self):
        fracs = {}
        for n in range(18, 33, 2):
            r = solve_delsarte(n)["R"]
            fracs[n] = r - (r.numerator // r.denominator)
        self.assertEqual(fracs[18], Fraction(2, 3))
        self.assertEqual(fracs[24], Fraction(31, 35))
        self.assertTrue(all(0 < f < 1 for f in fracs.values()))

    def test_drop_binding_constraint_raises(self):
        base = solve_delsarte(24)
        binding = [k for k, y in base["dual"].items() if y > 0]
        self.assertTrue(binding)
        for k in binding:
            raised = solve_delsarte(24, drop_k=(k,))["R"]
            self.assertGreaterEqual(raised, base["R"])


class TestBoundsAndCodes(unittest.TestCase):
    def test_classical_bounds_order(self):
        for n in range(18, 41, 2):
            r = solve_delsarte(n)["R"]
            self.assertLess(r, hamming_bound(n))
            self.assertLess(r, singleton_bound(n))
            self.assertGreater(r, gv_lower(n))

    def test_exact_small_codes(self):
        # A2(n,6) vét cạn clique; LP chẵn chỉ áp cho n chẵn.
        self.assertEqual(exact_code_size(8), 2)  # Plotkin: 2*floor(6/4)
        self.assertEqual(exact_code_size(9), 4)  # Plotkin: 2*floor(6/3)
        self.assertEqual(exact_code_size(10), 6)

    def test_golay(self):
        code = golay_code()
        self.assertEqual(len(set(code)), 4096)
        self.assertEqual(all_pairs_min_distance(code), 8)
        dist = distance_distribution(code)
        self.assertEqual(
            dist,
            {0: Fraction(1), 8: Fraction(759), 12: Fraction(2576),
             16: Fraction(759), 24: Fraction(1)},
        )

    def test_macwilliams_golay(self):
        b = macwilliams_b(golay_code(), 24)
        self.assertTrue(all(v >= 0 for v in b.values()))
        self.assertEqual(b[0], 4096)
        self.assertEqual(b[8], 4096 * 759)
        self.assertEqual(sum(b.values()), 2**24)  # sum_k K_k(i)=0 với i>0

    def test_macwilliams_congruence_greedy(self):
        # T_k = M*B_k nguyên; M lẻ -> T_k đồng dư C(n,k) mod 8,
        # M chẵn -> T_k chia hết cho 4. Kiểm trên mã tham lam thật.
        for n, seed in [(12, 1), (14, 2), (16, 3)]:
            code = greedy_code(n, seed=seed, restarts=3)
            m = len(code)
            self.assertGreaterEqual(all_pairs_min_distance(code), 6)
            b = macwilliams_b(code, n)
            for k in range(n + 1):
                t = m * b[k]
                self.assertEqual(t.denominator, 1)
                self.assertGreaterEqual(b[k], 0)
                if m % 2 == 1:
                    self.assertEqual(int(t) % 8, math.comb(n, k) % 8)
                else:
                    self.assertEqual(int(t) % 4, 0)

    def test_bk_not_integer_in_general(self):
        # Phản ví dụ nhỏ: B_k không nguyên nói chung, chỉ M*B_k nguyên.
        code = [0b0000, 0b0111, 0b1011]
        b = macwilliams_b(code, 4)
        self.assertTrue(any(v.denominator != 1 for v in b.values()))
        self.assertTrue(all((3 * v).denominator == 1 for v in b.values()))

    def test_constant_weight_caps(self):
        self.assertEqual(constant_weight_cap(24, 3), 8)
        self.assertEqual(constant_weight_cap(24, 22), 1)
        # Trần Johnson theo từng khoảng cách không cắn tại tối ưu LP
        # n=24/26/28 (x_i nằm dưới trần, trừ khả năng biên đóng gói).
        for n in (24, 26, 28):
            sol = solve_delsarte(n)
            for i, v in sol["x"].items():
                self.assertLessEqual(v, constant_weight_cap(n, i))

    def test_odd_m_bk_lower_bound(self):
        # M lẻ buộc B_k >= C(n,k)/M (mỗi S_u lẻ). Tại n=24,
        # M = floor(R) = 24107 lẻ: LP tăng cường tụt xuống dưới M,
        # loại M này; mức tụt xấp xỉ đúng 1.
        n = 24
        r = solve_delsarte(n)["R"]
        m = r.numerator // r.denominator
        self.assertEqual(m % 2, 1)
        lower = {k: Fraction(math.comb(n, k), m) for k in range(n // 2 + 1)}
        raised = solve_delsarte(n, bk_lower=lower)["R"]
        self.assertLess(raised, m)
        self.assertLess(abs(float(r - raised) - 1.0), 0.01)


if __name__ == "__main__":
    unittest.main()
