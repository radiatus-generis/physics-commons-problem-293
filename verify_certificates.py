#!/usr/bin/env python3
"""
Standalone, deterministic replay & verification script for PC-293 certificates:
  - certificates/cutoff_sign_certificate.json
  - submission/code.json

Uses exact integer and Fraction arithmetic (no floating-point root estimates)
to verify:
  1. The explicit signed equality witness (4circ24_L1_c0, n=23) with canonical
     M3-preserving stabilizer signs s(P) = (-1)^(wt(P)/2) and logical T-axis
     operators.
  2. Exact integer cutoff-sign equality 7^k D(1/7) = 0 at q_* = 3/7, positive
     pure-input acceptance 3^k A(1/3) > 0, P(1) = 0, P'(1) < 0, strictly
     positive difference P(1 - eps) > 0 immediately below the pure endpoint,
     and exact Fraction Sturm root count = 0 on (3/7, 1).
  3. The baseline [[25, 1, 9]] Bravyi-Kitaev code in submission/code.json,
     confirming d_C = 4, logical distance d_logical = 9 (minimum weight in
     C^perp \\ C), and full dual minimum weight d(C^perp) = 4.
"""

import json
import os
import sys
from fractions import Fraction
from math import comb

PAULI_TO_XZ = {"I": (0, 0), "X": (1, 0), "Y": (1, 1), "Z": (0, 1)}


def parse_signed_pauli(s):
    if s[0] == "+":
        sgn = 1
        body = s[1:]
    elif s[0] == "-":
        sgn = -1
        body = s[1:]
    else:
        raise ValueError(f"Expected +/- sign prefix in {s!r}")
    x = 0
    z = 0
    for i, ch in enumerate(body):
        bx, bz = PAULI_TO_XZ[ch]
        if bx:
            x |= 1 << i
        if bz:
            z |= 1 << i
    return sgn, x, z, len(body)


def mult_pauli_phase_mod4(x1, z1, x2, z2, n):
    """Return phase_mod4 such that P1 * P2 = i^phase_mod4 * (P1 ^ P2)."""
    ph = 0
    for i in range(n):
        a = ((x1 >> i) & 1) | (((z1 >> i) & 1) << 1)
        b = ((x2 >> i) & 1) | (((z2 >> i) & 1) << 1)
        # Remap 0:I, 1:X, 2:Z, 3:Y -> 0:I, 1:X, 2:Y, 3:Z
        if a == 2:
            a = 3
        elif a == 3:
            a = 2
        if b == 2:
            b = 3
        elif b == 3:
            b = 2
        if a != 0 and b != 0 and a != b:
            ph += 1 if ((b - a) % 3 == 1) else -1
    return ph % 4


def gf2_rref(rows, n):
    pivots = {}
    for x, z in rows:
        row = x | (z << n)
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


def symplectic_ip(x1, z1, x2, z2):
    return ((x1 & z2).bit_count() ^ (z1 & x2).bit_count()) & 1


def verify_signed_cosets_23(gens23, lx_op, ly_op, lz_op, expected_cert):
    """
    Enumerate all 2^22 elements of the signed stabilizer group S and all 4 signed
    logical cosets (S, X_bar*S, Y_bar*S, Z_bar*S), verify every element of S has
    canonical sign (-1)^(wt/2) (and +1 on valid codewords since -I not in S),
    and verify A(p), B_X(p), B_Y(p), B_Z(p), and D(p) directly against the
    integer cutoff certificate.
    """
    import numpy as np

    n = 23
    m = len(gens23)
    assert m == 22

    def enum_half(gs):
        h = len(gs)
        xs = np.zeros(1 << h, dtype=np.uint32)
        zs = np.zeros(1 << h, dtype=np.uint32)
        ss = np.ones(1 << h, dtype=np.int8)
        for b, (gsgn, gx, gz) in enumerate(gs):
            step = 1 << b
            for i in range(step):
                ph = mult_pauli_phase_mod4(xs[i], zs[i], gx, gz, n)
                assert ph in (0, 2)
                xs[step + i] = xs[i] ^ gx
                zs[step + i] = zs[i] ^ gz
                ss[step + i] = ss[i] * gsgn * (1 if ph == 0 else -1)
        return xs, zs, ss

    x1, z1, s1 = enum_half(gens23[:11])
    x2, z2, s2 = enum_half(gens23[11:])
    c_x1z1 = np.bitwise_count(x1 & z1).astype(np.int32)

    def coset_signed_enum(lsgn, lx, lz, check_stabilizer_sign=False):
        lx2 = lx ^ x2
        lz2 = lz ^ z2
        c1 = np.bitwise_count(lx & lz)
        c2 = np.bitwise_count(x2 & z2)
        c3 = np.bitwise_count(lz & x2)
        c4 = np.bitwise_count(lx2 & lz2)
        ph_l = (c1 + c2 + 2 * c3 - c4) % 4
        assert np.all((ph_l == 0) | (ph_l == 2))
        ls2 = lsgn * s2 * np.where(ph_l == 0, 1, -1)

        pos_cnt = np.zeros(n + 1, dtype=np.int64)
        neg_cnt = np.zeros(n + 1, dtype=np.int64)
        for i in range(len(x2)):
            rx = x1 ^ lx2[i]
            rz = z1 ^ lz2[i]
            ph = (
                c_x1z1
                + np.bitwise_count(lx2[i] & lz2[i])
                + 2 * np.bitwise_count(z1 & lx2[i])
                - np.bitwise_count(rx & rz)
            ) % 4
            assert np.all((ph == 0) | (ph == 2))
            sgn = s1 * ls2[i] * np.where(ph == 0, 1, -1)
            w = np.bitwise_count(rx | rz)
            if check_stabilizer_sign:
                expected_s = np.where(((w // 2) & 1) == 1, -1, 1)
                assert np.all(sgn == expected_s), "Stabilizer sign homomorphism violated in S"
            pos_cnt += np.bincount(w[sgn == 1], minlength=n + 1)
            neg_cnt += np.bincount(w[sgn == -1], minlength=n + 1)
        return (pos_cnt - neg_cnt).tolist()

    s_enum = coset_signed_enum(1, 0, 0, check_stabilizer_sign=True)
    bx_enum = coset_signed_enum(*lx_op)
    by_enum = coset_signed_enum(*ly_op)
    bz_enum = coset_signed_enum(*lz_op)

    assert all(s_enum[w] == 0 for w in range(1, n + 1, 2))
    assert all(bx_enum[w] == 0 for w in range(0, n, 2))
    assert all(by_enum[w] == 0 for w in range(0, n, 2))
    assert all(bz_enum[w] == 0 for w in range(0, n, 2))

    A_even = [s_enum[w] for w in range(0, n, 2)]
    BX_odd = [bx_enum[w] for w in range(1, n + 1, 2)]
    BY_odd = [by_enum[w] for w in range(1, n + 1, 2)]
    BZ_odd = [bz_enum[w] for w in range(1, n + 1, 2)]
    assert BX_odd == BY_odd == BZ_odd
    B_odd = [BX_odd[m] + BY_odd[m] + BZ_odd[m] for m in range(len(BX_odd))]
    D_odd = [B_odd[m] - 3 * A_even[m] for m in range(len(A_even))]

    assert A_even == expected_cert["A_even"]
    assert B_odd == expected_cert["B_odd"]
    assert D_odd == expected_cert["D_odd"]

    k = (n - 1) // 2
    P_t = [D_odd[m] * (3 ** (k - m)) for m in range(k + 1)]
    assert poly_eval(P_t, Fraction(3, 7)) == 0
    assert sum(A_even[m] * (3 ** (k - m)) for m in range(k + 1)) == expected_cert["integer_pure_acceptance_3k_A_at_1_3"] > 0
    assert int(poly_eval(poly_deriv(P_t), Fraction(1))) == expected_cert["integer_P_prime_at_1"] < 0
    return A_even, BX_odd, BY_odd, BZ_odd, D_odd


def weight_enumerator_exact(gens_xz, n):
    """Exact even-weight enumerator C_0, C_2, ..., C_{n-1} using Gray-code enumeration."""
    try:
        import numpy as np

        m = len(gens_xz)
        half = m // 2
        x1 = np.zeros(1 << half, dtype=np.uint32)
        z1 = np.zeros(1 << half, dtype=np.uint32)
        for b in range(half):
            step = 1 << b
            gx, gz = gens_xz[b]
            x1[step : 2 * step] = x1[:step] ^ gx
            z1[step : 2 * step] = z1[:step] ^ gz
        rem = m - half
        x2 = np.zeros(1 << rem, dtype=np.uint32)
        z2 = np.zeros(1 << rem, dtype=np.uint32)
        for b in range(rem):
            step = 1 << b
            gx, gz = gens_xz[half + b]
            x2[step : 2 * step] = x2[:step] ^ gx
            z2[step : 2 * step] = z2[:step] ^ gz
        cnt = np.zeros(n + 1, dtype=np.int64)
        for i in range(len(x2)):
            w = np.bitwise_count((x1 ^ x2[i]) | (z1 ^ z2[i]))
            cnt += np.bincount(w, minlength=n + 1)
        return cnt.tolist()
    except ImportError:
        m = len(gens_xz)
        cnt = [0] * (n + 1)
        cur_x = 0
        cur_z = 0
        cnt[0] = 1
        prev_gray = 0
        for i in range(1, 1 << m):
            gray = i ^ (i >> 1)
            diff = gray ^ prev_gray
            bit = diff.bit_length() - 1
            gx, gz = gens_xz[bit]
            cur_x ^= gx
            cur_z ^= gz
            cnt[(cur_x | cur_z).bit_count()] += 1
            prev_gray = gray
        return cnt


def krawtchouk(n, w, j):
    s = 0
    for r in range(w + 1):
        if r <= j and (w - r) <= (n - j):
            term = comb(n - j, w - r) * (3 ** (w - r)) * comb(j, r)
            s += -term if (r & 1) else term
    return s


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


def verify_integer_certificate(gens_xz, n, expected_cert):
    k = (n - 1) // 2
    cnt = weight_enumerator_exact(gens_xz, n)
    scale = 4 ** k
    C_even = [cnt[w] for w in range(0, n, 2)]
    A_even = [(-1 if ((w // 2) & 1) else 1) * cnt[w] for w in range(0, n, 2)]
    B_odd = []
    D_odd = []
    d_C = next((w for w in range(2, n + 1, 2) if cnt[w] > 0), n + 1)
    d_logical = n + 1
    for m in range(k + 1):
        w = 2 * m + 1
        s = sum(krawtchouk(n, w, j) * cnt[j] for j in range(0, n + 1, 2) if cnt[j])
        assert s % scale == 0
        cp = s // scale
        if cp > 0 and w < d_logical:
            d_logical = w
        sgn = (
            (-1 if (((w + 1) // 2) & 1) else 1)
            if (n & 3) == 3
            else (-1 if (((w - 1) // 2) & 1) else 1)
        )
        bw = sgn * cp
        dw = bw - 3 * A_even[m]
        B_odd.append(bw)
        D_odd.append(dw)

    P_t = [D_odd[m] * (3 ** (k - m)) for m in range(k + 1)]
    cutoff_7k_D = sum(D_odd[m] * (7 ** (k - m)) for m in range(k + 1))
    pure_3k_A = sum(A_even[m] * (3 ** (k - m)) for m in range(k + 1))
    pure_3k_D = sum(P_t)
    P_prime_1 = int(poly_eval(poly_deriv(P_t), Fraction(1)))
    P_999_1000 = poly_eval(P_t, Fraction(999, 1000))

    # Exact Fraction Sturm root count on (3/7, 1) after deflating t=1 and t=0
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
    chain = sturm_chain(p)
    roots_0_1 = sign_variations([poly_eval(s, Fraction(0)) for s in chain]) - sign_variations(
        [poly_eval(s, Fraction(1)) for s in chain]
    )
    roots_above_3_7 = sign_variations(
        [poly_eval(s, Fraction(3, 7)) for s in chain]
    ) - sign_variations([poly_eval(s, Fraction(1)) for s in chain])

    assert d_C == expected_cert["d_C"]
    assert d_logical == expected_cert["d_logical"]
    assert min(d_C, d_logical) == expected_cert["d_dual_full"]
    assert C_even == expected_cert["C_even"]
    assert A_even == expected_cert["A_even"]
    assert B_odd == expected_cert["B_odd"]
    assert D_odd == expected_cert["D_odd"]
    assert cutoff_7k_D == expected_cert["integer_cutoff_7k_D_at_1_7"] == 0
    assert pure_3k_A == expected_cert["integer_pure_acceptance_3k_A_at_1_3"] > 0
    assert pure_3k_D == expected_cert["integer_pure_D_at_1_3"] == 0
    assert P_prime_1 == expected_cert["integer_P_prime_at_1"] < 0
    assert f"{P_999_1000.numerator}/{P_999_1000.denominator}" == expected_cert["P_at_999_1000_exact"]
    assert P_999_1000 > 0
    assert roots_0_1 == expected_cert["sturm_roots_0_1"]
    assert roots_above_3_7 == expected_cert["sturm_roots_above_3_7"] == 0
    return d_C, d_logical, min(d_C, d_logical), cutoff_7k_D, pure_3k_A, P_prime_1


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(root, "certificates", "cutoff_sign_certificate.json")
    with open(cert_path, "r") as f:
        cert = json.load(f)

    # 1. Verify signed equality witness (4circ24_L1_c0, n=23)
    wit = cert["equality_witness_signed_code"]
    n23 = wit["n"]
    signed_gens = wit["signed_generators"]
    assert len(signed_gens) == 22
    gens23 = []
    for idx, sg in enumerate(signed_gens):
        sgn, gx, gz, length = parse_signed_pauli(sg)
        assert length == n23
        assert sg[1:] == wit["stabilizer_generators"][idx]
        assert sgn == wit["sign_vector"][idx]
        w = (gx | gz).bit_count()
        canonical_sgn = -1 if ((w // 2) & 1) else 1
        assert sgn == canonical_sgn, f"Generator {idx} sign mismatch"
        gens23.append((sgn, gx, gz))

    # Check commutativity, linear independence, and M3-preserving sign homomorphism
    for i in range(len(gens23)):
        for j in range(i + 1, len(gens23)):
            s1, x1, z1 = gens23[i]
            s2, x2, z2 = gens23[j]
            assert symplectic_ip(x1, z1, x2, z2) == 0, f"Non-commuting generators ({i},{j})"
            ph = mult_pauli_phase_mod4(x1, z1, x2, z2, n23)
            assert ph in (0, 2)
            w3 = ((x1 ^ x2) | (z1 ^ z2)).bit_count()
            prod_sgn = s1 * s2 * (1 if ph == 0 else -1)
            assert prod_sgn == (-1 if ((w3 // 2) & 1) else 1)

    pivs23 = gf2_rref([(gx, gz) for _, gx, gz in gens23], n23)
    assert len(pivs23) == 22

    # Check logical operators: X_bar, Z_bar (positive Y word), Y_bar = i * X_bar * Z_bar (positive Z word)
    logical_ops = {}
    for lkey in ("logical_x", "logical_y", "logical_z"):
        lsgn, lx, lz, l_len = parse_signed_pauli(wit[lkey])
        assert l_len == n23
        assert not in_gf2_span(pivs23, lx, lz, n23)
        for _, gx, gz in gens23:
            assert symplectic_ip(lx, lz, gx, gz) == 0
        logical_ops[lkey] = (lsgn, lx, lz)

    sx, xx, zx = logical_ops["logical_x"]
    sy, xy, zy = logical_ops["logical_y"]
    sz, xz, zz = logical_ops["logical_z"]
    # Explicit i * X_bar * Z_bar with full phase tracking (i)^phase
    ixz_phase = (1 + mult_pauli_phase_mod4(xx, zx, xz, zz, n23)) % 4
    assert ixz_phase in (0, 2), f"Expected real phase for i*X*Z, got i^{ixz_phase}"
    ixz_sgn = sx * sz * (1 if ixz_phase == 0 else -1)
    ixz_x = xx ^ xz
    ixz_z = zx ^ zz
    assert in_gf2_span(pivs23, ixz_x ^ xy, ixz_z ^ zy, n23), "i*X*Z must equal Y_bar up to S"
    assert ixz_sgn == sy and (ixz_x, ixz_z) == (xy, zy), "i*X*Z must equal signed Y_bar"
    # Verify pairwise anti-commutation of X_bar, Y_bar, Z_bar
    assert symplectic_ip(xx, zx, xz, zz) == 1
    assert symplectic_ip(xx, zx, xy, zy) == 1
    assert symplectic_ip(xy, zy, xz, zz) == 1

    # Enumerate all 2^22 elements of S and all 4 signed logical cosets (S, X_bar*S, Y_bar*S, Z_bar*S)
    verify_signed_cosets_23(
        gens23,
        logical_ops["logical_x"],
        logical_ops["logical_y"],
        logical_ops["logical_z"],
        cert["family_floor"]["integer_certificate"],
    )
    print(
        "[PASS] Signed stabilizer group (2^22) & 4 logical cosets (S, X*S, Y*S, Z*S) "
        "verified: i*X*Z = +Y_bar, s(S) = +1 on codewords, A/B_X/B_Y/B_Z/D match certificate"
    )

    res23 = verify_integer_certificate(
        [(gx, gz) for _, gx, gz in gens23], n23, cert["family_floor"]["integer_certificate"]
    )
    print(
        f"[PASS] Family floor & signed witness 4circ24_L1_c0 (n=23): "
        f"d_C={res23[0]}, d_logical={res23[1]}, d_dual_full={res23[2]}, "
        f"7^11*D(1/7)={res23[3]}, 3^11*A(1/3)={res23[4]}, P'(1)={res23[5]}, "
        f"sturm_roots_(3/7,1)=0"
    )

    # 2. Verify submission/code.json ([[25, 1, 9]] Bravyi-Kitaev)
    code_path = os.path.join(root, "submission", "code.json")
    with open(code_path, "r") as f:
        code25 = json.load(f)
    gens25 = []
    for sg in code25["generators"]:
        _, gx, gz, length = parse_signed_pauli(sg)
        assert length == 25
        gens25.append((gx, gz))
    pivs25 = gf2_rref(gens25, 25)
    assert len(pivs25) == 24
    res25 = verify_integer_certificate(
        gens25, 25, cert["baseline_25_qubit_signed_code"]["integer_certificate"]
    )
    print(
        f"[PASS] Baseline [[25,1,9]] code (submission/code.json): "
        f"d_C={res25[0]}, d_logical={res25[1]}, d_dual_full={res25[2]}, "
        f"7^12*D(1/7)={res25[3]}, 3^12*A(1/3)={res25[4]}, P'(1)={res25[5]}, "
        f"sturm_roots_(3/7,1)=0"
    )

    # 3. Reproduce full canonical shortened four-circulant [24,12]_4 -> [23,11]_4 integer cutoff tally
    from family_cutoff_tally import run_family_cutoff_tally

    tally = run_family_cutoff_tally()
    expected_tally = cert["family_floor"]["canonical_orbit_tally"]
    assert tally["total_canonical_parents"] == expected_tally["total_canonical_parents"] == 355
    assert tally["total_canonical_representatives"] == expected_tally["total_canonical_representatives"] == 1420
    assert tally["without_wt2_count"] == expected_tally["without_wt2_count"] == 1412
    assert tally["pass_A13_gt0_and_D13_eq0"] == expected_tally["pass_A13_gt0_and_D13_eq0"] == 380
    assert tally["attaining_floor_3_7"] == expected_tally["attaining_floor_3_7"] == 4
    assert tally["below_3_7"] == expected_tally["below_3_7"] == 0
    print(
        f"[PASS] Family-wide integer cutoff tally: "
        f"canon_parents={tally['total_canonical_parents']}, "
        f"canon_reps={tally['total_canonical_representatives']}, "
        f"without_wt2={tally['without_wt2_count']}, "
        f"pass_A13_D13={tally['pass_A13_gt0_and_D13_eq0']}, "
        f"floor_3_7={tally['attaining_floor_3_7']}, "
        f"below_3_7={tally['below_3_7']}"
    )
    print("All integer cutoff-sign certificates, signed cosets, and family tally VERIFIED.")


if __name__ == "__main__":
    main()
