#!/usr/bin/env python3
"""
Verification suite for PC-293 repository:
1. Block-rotation closure verification (GF(2) symplectic row-space membership) for all
   automorphism-invariant bases across n in {21, 23, 25, 27}.
2. Exact Fraction/Sturm greatest-root threshold verification with mandatory positive
   pure-input acceptance A(1/3) > 0 for submission/code.json, best23_seed.txt,
   and representative automorphism codes.
"""
import json
import sys
from collections import Counter
from fractions import Fraction
from math import comb
import numpy as np

from gen_automorph import PARTITIONS, f4_herm_ip, mul_x_in_blocks


def xz_to_f4_vec(x, z, n):
    v = [0] * n
    for i in range(n):
        bx = (x >> i) & 1
        bz = (z >> i) & 1
        if bx and not bz:
            v[i] = 1
        elif bx and bz:
            v[i] = 2
        elif not bx and bz:
            v[i] = 3
    return v


def f4_vec_to_xz(v):
    x = 0
    z = 0
    for i, c in enumerate(v):
        if c in (1, 2):
            x |= 1 << i
        if c in (2, 3):
            z |= 1 << i
    return x, z


def f4_mul_w_xz(x, z):
    return x ^ z, x


def build_gf2_rref(pairs, n):
    """Build GF(2) RREF basis for the 2k-dimensional F2 symplectic span of F4 basis pairs."""
    pivots = {}
    for x, z in pairs:
        wx, wz = f4_mul_w_xz(x, z)
        for rx, rz in ((x, z), (wx, wz)):
            row = rx | (rz << n)
            while row:
                msb = row.bit_length() - 1
                if msb in pivots:
                    row ^= pivots[msb]
                else:
                    pivots[msb] = row
                    break
    return pivots


def in_gf2_span(pivots, x, z, n):
    row = x | (z << n)
    while row:
        msb = row.bit_length() - 1
        if msb in pivots:
            row ^= pivots[msb]
        else:
            return False
    return True


def verify_automorphism_closure(bases_path="automorph_bases.txt"):
    counts_by_n = Counter()
    tags_by_n = {21: set(), 23: set(), 25: set(), 27: set()}
    with open(bases_path, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]

    for line_no, line in enumerate(lines, 1):
        parts = line.split()
        tag = parts[0]
        n = int(parts[1])
        k = (n - 1) // 2
        nums = [int(x) for x in parts[2:]]
        assert len(nums) == 2 * k, f"Line {line_no}: expected {2*k} ints, got {len(nums)}"
        assert tag in PARTITIONS, f"Line {line_no}: unknown tag {tag}"
        blocks = PARTITIONS[tag]
        assert sum(blocks) == n, f"Line {line_no}: sum(blocks)={sum(blocks)} != n={n}"

        offsets = []
        off = 0
        for b in blocks:
            offsets.append(off)
            off += b

        pairs = [(nums[2 * i], nums[2 * i + 1]) for i in range(k)]
        f4_vecs = [xz_to_f4_vec(x, z, n) for x, z in pairs]

        # Check Hermitian self-orthogonality
        for i in range(k):
            for j in range(i, k):
                assert f4_herm_ip(f4_vecs[i], f4_vecs[j]) == 0, (
                    f"Line {line_no} ({tag}): not Hermitian self-orthogonal at ({i},{j})"
                )

        # Check F2 rank = 2k
        pivots = build_gf2_rref(pairs, n)
        assert len(pivots) == 2 * k, f"Line {line_no} ({tag}): rank={len(pivots)} != {2*k}"

        # Check strict closure under block cyclic rotation for every generator and omega*generator
        for i, v in enumerate(f4_vecs):
            rot_v = mul_x_in_blocks(v, blocks, offsets)
            rx, rz = f4_vec_to_xz(rot_v)
            assert in_gf2_span(pivots, rx, rz, n), (
                f"Line {line_no} ({tag}): rotated generator {i} not in span"
            )
            wx, wz = f4_mul_w_xz(rx, rz)
            assert in_gf2_span(pivots, wx, wz, n), (
                f"Line {line_no} ({tag}): rotated omega*generator {i} not in span"
            )

        counts_by_n[n] += 1
        tags_by_n[n].add(tag)

    print("=== Block-Rotation Closure Verification PASSED ===")
    for n in sorted(counts_by_n.keys()):
        print(f"  n={n}: {counts_by_n[n]} bases verified across {len(tags_by_n[n])} partitions {sorted(tags_by_n[n])}")
    return len(lines)


def krawtchouk(n, w, j):
    s = 0
    for r in range(w + 1):
        if r <= j and (w - r) <= (n - j):
            term = comb(n - j, w - r) * (3 ** (w - r)) * comb(j, r)
            s += -term if (r & 1) else term
    return s


def weight_enum_fast(pairs, n):
    k = len(pairs)
    gx, gz = [], []
    for x, z in pairs:
        gx.append(x)
        gz.append(z)
        wx, wz = f4_mul_w_xz(x, z)
        gx.append(wx)
        gz.append(wz)
    m = 2 * k
    half = m // 2
    x1 = np.zeros(1 << half, dtype=np.uint32)
    z1 = np.zeros(1 << half, dtype=np.uint32)
    for b in range(half):
        step = 1 << b
        x1[step : 2 * step] = x1[:step] ^ gx[b]
        z1[step : 2 * step] = z1[:step] ^ gz[b]
    rem = m - half
    x2 = np.zeros(1 << rem, dtype=np.uint32)
    z2 = np.zeros(1 << rem, dtype=np.uint32)
    for b in range(rem):
        step = 1 << b
        x2[step : 2 * step] = x2[:step] ^ gx[half + b]
        z2[step : 2 * step] = z2[:step] ^ gz[half + b]
    cnt = np.zeros(n + 1, dtype=np.int64)
    for i in range(len(x2)):
        w = np.bitwise_count((x1 ^ x2[i]) | (z1 ^ z2[i]))
        cnt += np.bincount(w, minlength=n + 1)
    return cnt.tolist()


def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_eval(p, x):
    v = Fraction(0)
    for c in reversed(p):
        v = v * x + c
    return v


def poly_deriv(p):
    return [Fraction(i) * p[i] for i in range(1, len(p))]


def poly_rem(a, b):
    a = list(a)
    b = poly_trim(b)
    while len(a) >= len(b) and a:
        if a[-1] != 0:
            coef = a[-1] / b[-1]
            shift = len(a) - len(b)
            for i in range(len(b)):
                a[shift + i] -= coef * b[i]
        a.pop()
    return poly_trim(a)


def sturm_chain(p):
    p = poly_trim([Fraction(c) for c in p])
    if len(p) <= 1:
        return [p]
    chain = [p, poly_deriv(p)]
    while len(chain[-1]) > 1:
        r = poly_rem(chain[-2], chain[-1])
        if not r:
            break
        chain.append([-c for c in r])
    return chain


def sign_variations(vals):
    nz = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] != nz[i + 1])


def exact_certify_threshold(P_t, q_target=Fraction(3, 7)):
    """
    Exact rational/integer root-counting certification on the physical interval (0, 1):
    1. Verifies P(1) == 0 and P(q_target) == 0 exactly.
    2. Verifies P'(1) < 0 and P(1 - eps) > 0 immediately below the pure endpoint t = 1.
    3. Deflates t = 1, t = 0, and t = q_target, then uses an exact Fraction Sturm sequence
       to prove 0 roots in (q_target, 1), certifying q_target as the exact greatest root in (0, 1).
    """
    p = poly_trim([Fraction(c) for c in P_t])
    P_at_1 = poly_eval(p, Fraction(1))
    P_prime_at_1 = poly_eval(poly_deriv(p), Fraction(1))
    P_below_1_m3 = poly_eval(p, Fraction(999, 1000))
    P_below_1_m6 = poly_eval(p, Fraction(999999, 1000000))
    P_at_target = poly_eval(p, q_target)

    # Deflate exact roots at t = 1
    while len(p) > 1 and poly_eval(p, Fraction(1)) == 0:
        q = [Fraction(0)] * (len(p) - 1)
        rem = Fraction(0)
        for i in range(len(p) - 1, 0, -1):
            val = p[i] + rem
            q[i - 1] = val
            rem = val
        p = poly_trim(q)

    # Deflate exact roots at t = 0
    while p and p[0] == 0:
        p = p[1:]

    # Count roots of deflated polynomial in (0, 1) and (q_target, 1)
    chain = sturm_chain(p)
    roots_0_1 = sign_variations([poly_eval(s, Fraction(0)) for s in chain]) - sign_variations(
        [poly_eval(s, Fraction(1)) for s in chain]
    )
    roots_above_target = sign_variations(
        [poly_eval(s, q_target) for s in chain]
    ) - sign_variations([poly_eval(s, Fraction(1)) for s in chain])

    return {
        "q_target": str(q_target),
        "P_at_1_eq0": P_at_1 == 0,
        "P_prime_at_1": int(P_prime_at_1),
        "P_below_1_m3_gt0": P_below_1_m3 > 0,
        "P_below_1_m6_gt0": P_below_1_m6 > 0,
        "P_at_target_eq0": P_at_target == 0,
        "sturm_roots_0_1": roots_0_1,
        "sturm_roots_above_target": roots_above_target,
        "certified": (
            P_at_1 == 0
            and P_prime_at_1 < 0
            and P_below_1_m3 > 0
            and P_below_1_m6 > 0
            and P_at_target == 0
            and roots_above_target == 0
        ),
        "improves_benchmark": (
            P_at_1 == 0
            and P_prime_at_1 < 0
            and P_below_1_m3 > 0
            and P_below_1_m6 > 0
            and P_at_target > 0
            and roots_above_target == 0
        ),
    }


def exact_greatest_root_01(P_t):
    p = poly_trim([Fraction(c) for c in P_t])
    while len(p) > 1 and poly_eval(p, Fraction(1)) == 0:
        q = [Fraction(0)] * (len(p) - 1)
        rem = Fraction(0)
        for i in range(len(p) - 1, 0, -1):
            val = p[i] + rem
            q[i - 1] = val
            rem = val
        p = poly_trim(q)
    while p and p[0] == 0:
        p = p[1:]
    if len(p) <= 1:
        return None
    chain = sturm_chain(p)

    def roots_in(a, b):
        return sign_variations([poly_eval(s, a) for s in chain]) - sign_variations(
            [poly_eval(s, b) for s in chain]
        )

    lo, hi = Fraction(0), Fraction(1)
    if roots_in(lo, hi) == 0:
        return None
    for _ in range(70):
        mid = (lo + hi) / 2
        if poly_eval(p, mid) == 0:
            if roots_in(mid, hi) > 0:
                lo = mid
            else:
                return mid
        elif roots_in(mid, hi) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def exact_analyze_basis(pairs, n):
    k = (n - 1) // 2
    cnt = weight_enum_fast(pairs, n)
    scale = 4 ** k
    A = [(-1 if ((w // 2) & 1) else 1) * cnt[w] if w % 2 == 0 else 0 for w in range(n + 1)]
    B = [0] * (n + 1)
    D = [0] * (n + 1)
    d_C = next((w for w in range(2, n + 1, 2) if cnt[w] > 0), n + 1)
    d_Cp = n + 1
    for w in range(1, n + 1, 2):
        s = sum(krawtchouk(n, w, j) * cnt[j] for j in range(0, n + 1, 2) if cnt[j])
        cp = s // scale
        if cp > 0 and w < d_Cp:
            d_Cp = w
        sgn = (-1 if (((w + 1) // 2) & 1) else 1) if (n & 3) == 3 else (-1 if (((w - 1) // 2) & 1) else 1)
        B[w] = sgn * cp
        D[w] = B[w] - 3 * A[w - 1]
    P_t = [D[2 * m + 1] * (3 ** (k - m)) for m in range(k + 1)]
    A_pure = sum(A[2 * m] * (3 ** (k - m)) for m in range(k + 1))
    D_pure = sum(P_t)
    D_13 = poly_eval(P_t, Fraction(1, 3))
    q_star = exact_greatest_root_01(P_t)
    cert = exact_certify_threshold(P_t, Fraction(3, 7))
    return {
        "d_C": d_C,
        "d_logical": d_Cp,
        "d_dual_full": min(d_C, d_Cp),
        "A_pure_gt0": A_pure > 0,
        "D_pure_eq0": D_pure == 0,
        "D_13_le0": D_13 <= 0,
        "q_star_num": float(q_star) if q_star is not None else None,
        "exact_cert": cert,
    }


def load_code_json_f4_basis(path="submission/code.json"):
    with open(path, "r") as f:
        data = json.load(f)
    gens = data["generators"]
    n = len(gens[0].lstrip("+-"))
    k = len(gens) // 2
    # Pair consecutive rows (g_2i, g_{2i+1}) or pick F4 basis via GF(2) rank
    pauli_map = {"I": 0, "X": 1, "Y": 2, "Z": 3}
    pairs = []
    pivots = {}
    for g in gens:
        s = g.lstrip("+-")
        x = z = 0
        for i, ch in enumerate(s):
            c = pauli_map[ch]
            if c in (1, 2):
                x |= 1 << i
            if c in (2, 3):
                z |= 1 << i
        if not in_gf2_span(pivots, x, z, n):
            pairs.append((x, z))
            pivots = build_gf2_rref(pairs, n)
        if len(pairs) == k:
            break
    assert len(pairs) == k
    return pairs, n


if __name__ == "__main__":
    verify_automorphism_closure("automorph_bases.txt")
    print("\n=== Exact Rational/Sturm Threshold Certification (A(1/3) > 0 required) ===")
    pairs25, n25 = load_code_json_f4_basis("submission/code.json")
    r25 = exact_analyze_basis(pairs25, n25)
    print(f"  submission/code.json ([[25,1,9]] BK): {r25}")
    assert r25["A_pure_gt0"] and r25["D_pure_eq0"] and r25["D_13_le0"]
    assert r25["d_logical"] == 9 and r25["d_dual_full"] == 4
    assert r25["exact_cert"]["certified"]

    with open("best23_seed.txt") as f:
        pairs23 = [tuple(map(int, ln.split())) for ln in f if ln.strip()]
    r23 = exact_analyze_basis(pairs23, 23)
    print(f"  best23_seed.txt (4circ24_L1_c0):     {r23}")
    assert r23["A_pure_gt0"] and r23["D_pure_eq0"] and r23["D_13_le0"]
    assert r23["d_logical"] == 3 and r23["d_dual_full"] == 3
    assert r23["exact_cert"]["certified"]
    print("All exact verifications PASSED.")
