"""Benchmark 8 bảng cho delsarte-lab. Chạy: python3 -m benchmarks.bench"""

import math
import time
from fractions import Fraction

from delsarte.core import (
    constant_weight_cap,
    exact_code_size,
    golay_code,
    greedy_code,
    gv_lower,
    hamming_bound,
    macwilliams_b,
    singleton_bound,
    solve_delsarte,
    verify_certificate,
)

CERTS = {24: 24096, 26: 84236, 28: 291230, 36: 48152788, 62: 1133420462135044}


def floor_frac(r):
    fl = r.numerator // r.denominator
    return fl, r - fl


def table1():
    print("== Bảng 1: R_n chính xác, n chẵn 10..44 (LP chẵn + đóng gói)")
    print("n | R_n (thập phân) | floor | phần lẻ | mẫu số | floor-1 | x_{n-2}+x_n")
    for n in range(10, 45, 2):
        sol = solve_delsarte(n)
        fl, fr = floor_frac(sol["R"])
        pack = sol["x"].get(n - 2, 0) + sol["x"].get(n, 0)
        print(
            f"{n} | {float(sol['R']):.6f} | {fl} | {float(fr):.6f} | "
            f"{sol['R'].denominator} | {fl - 1} | {float(pack):.4f}"
        )


def table2():
    print("\n== Bảng 2: đóng góp từng thành phần LP, n chẵn 18..44")
    print("n | R (đầy đủ) | lãi đóng gói (không đóng gói - đầy đủ) | "
          "chênh giới hạn chẵn (không giới hạn - chẵn, đều không đóng gói)")
    for n in range(18, 45, 2):
        full = solve_delsarte(n)["R"]
        nopack = solve_delsarte(n, packing=False)["R"]
        unrestr = solve_delsarte(n, packing=False, even=False)["R"]
        print(
            f"{n} | {float(full):.4f} | {float(nopack - full):.4f} | "
            f"{float(unrestr - nopack):.4f}"
        )


def table3():
    print("\n== Bảng 3: floor(R_n)-1 so chứng chỉ abstract công bố")
    print("n | R_n chính xác | floor(R_n)-1 | chứng chỉ | chênh | chênh tương đối")
    for n, cert in CERTS.items():
        r = solve_delsarte(n)["R"]
        fl, _ = floor_frac(r)
        print(
            f"{n} | {r} | {fl - 1} | {cert} | {fl - 1 - cert} | "
            f"{(fl - 1 - cert) / cert:.3e}"
        )


def table4():
    print("\n== Bảng 4: chứng chỉ đối ngẫu n=24/26/28 và độ nhạy bỏ ràng buộc")
    for n in (24, 26, 28):
        sol = solve_delsarte(n)
        checks, f = verify_certificate(n, sol)
        support = {k: str(v) for k, v in sol["dual"].items() if v > 0}
        slack = {
            i: float(-f[i] - 1)
            for i in range(6, n + 1, 2)
            if -f[i] > 1
        }
        print(f"n={n} R={sol['R']} z={sol['z']} kiểm chứng={checks['all']}")
        print(f"  y_k > 0: {support}")
        print(f"  khe -f(i)-1 > 0 tại i chẵn: {slack}")
    base = solve_delsarte(24)
    print("n=24, bỏ từng ràng buộc k đang cắn (y_k>0): R tăng bao nhiêu")
    for k, y in base["dual"].items():
        if y > 0:
            raised = solve_delsarte(24, drop_k=(k,))["R"]
            print(f"  bỏ k={k}: R {float(base['R']):.4f} -> {float(raised):.4f} "
                  f"(+{float(raised - base['R']):.4f})")


def table5():
    print("\n== Bảng 5: LP so cận cổ điển, n chẵn 18..62")
    print("n | floor(R)-1 | Hamming floor | tỉ số Hamming/R | Singleton/R | GV dưới")
    for n in range(18, 63, 2):
        r = solve_delsarte(n)["R"]
        fl, _ = floor_frac(r)
        ham = hamming_bound(n)
        print(
            f"{n} | {fl - 1} | {ham.numerator // ham.denominator} | "
            f"{float(ham / r):.4f} | {float(singleton_bound(n) / r):.4f} | "
            f"{gv_lower(n)}"
        )


def table6():
    print("\n== Bảng 6: A2(n,6) vét cạn clique n=8..10 so LP")
    for n in (8, 9, 10):
        exact = exact_code_size(n)
        if n % 2 == 0:
            r = solve_delsarte(n)["R"]
            print(f"n={n} A2={exact} R_n={r} (LP chẵn+đóng gói; "
                  f"đóng gói chỉ khẳng định cho n>=18)")
            r_np = solve_delsarte(n, packing=False)["R"]
            print(f"     R không đóng gói={r_np}")
        else:
            r = solve_delsarte(n, packing=False, even=False)["R"]
            print(f"n={n} A2={exact} R không giới hạn={r}")
    code = golay_code()
    print(f"Golay [24,12,8]: {len(code)} từ, B_k khác 0 tại k="
          f"{[k for k, v in macwilliams_b(code, 24).items() if v]}")


def table7():
    print("\n== Bảng 7: hạt nhân nguyên — B_k, đồng dư T_k, ứng viên M lẻ")
    for n in (24, 26, 28):
        r = solve_delsarte(n)["R"]
        fl, fr = floor_frac(r)
        print(f"n={n} R={float(r):.6f} floor={fl} (lẻ={fl % 2 == 1}) "
              f"phần lẻ={float(fr):.6f} mẫu số R={r.denominator}")
        for m in range(fl, fl - 4, -1):
            if m % 2 == 1:
                lower = {
                    k: Fraction(math.comb(n, k), m)
                    for k in range(n // 2 + 1)
                }
                raised = solve_delsarte(n, bk_lower=lower)["R"]
                print(f"  M lẻ={m}: LP + B_k>=C(n,k)/M cho R<={float(raised):.6f} "
                      f"(tụt {float(r - raised):.6f}; loại M: {raised < m})")
    for n, seed in [(12, 1), (14, 2), (16, 3), (18, 4)]:
        code = greedy_code(n, seed=seed, restarts=3)
        m = len(code)
        b = macwilliams_b(code, n)
        ok = all(
            (m * b[k]).denominator == 1
            and b[k] >= 0
            and (int(m * b[k]) % 8 == math.comb(n, k) % 8 if m % 2
                 else int(m * b[k]) % 4 == 0)
            for k in range(n + 1)
        )
        print(f"mã tham lam n={n}: |C|={m} đồng dư T_k khớp: {ok}")


def table8():
    print("\n== Bảng 8: trần Johnson từng khoảng cách + phần lẻ n tới 120")
    for n in (24, 26, 28, 36):
        sol = solve_delsarte(n)
        rows = []
        for i, v in sorted(sol["x"].items()):
            cap = constant_weight_cap(n, i)
            rows.append(f"i={i}: x={float(v):.2f}/trần {cap}")
        print(f"n={n} " + "; ".join(rows))
    binding = []
    fracs = {}
    for n in range(18, 121, 2):
        sol = solve_delsarte(n)
        if solve_delsarte(n, packing=False)["R"] > sol["R"]:
            binding.append(n)
        _, fr = floor_frac(sol["R"])
        fracs[n] = fr
    print(f"đóng gói cắn tại n chẵn 18..120: {binding}")
    print(f"số độ dài: {len(binding)}/{len(fracs)}")
    near_int = [n for n, f in fracs.items() if f < Fraction(1, 20)]
    print(f"phần lẻ R_n < 0,05 tại n: {near_int}")
    dens = sorted({solve_delsarte(n)["R"].denominator for n in range(18, 61, 2)})
    print(f"mẫu số R_n (rút gọn) n chẵn 18..60: {dens}")


def main():
    start = time.time()
    table1()
    table2()
    table3()
    table4()
    table5()
    table6()
    table7()
    table8()
    print(f"\nTổng thời gian benchmark: {time.time() - start:.1f} giây")


if __name__ == "__main__":
    main()
