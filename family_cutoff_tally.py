#!/usr/bin/env python3
"""
Deterministic, fast family-wide integer cutoff tally for the canonical shortened
four-circulant [24, 12]_4 -> [23, 11]_4 Hermitian self-orthogonal code family
(shortenings of parents without weight-two words, canonical M3-preserving signs
s(P) = (-1)^(wt(P)/2), and logical T-axis decoding).

Symmetry reductions applied to exhaustively cover the entire family:
  1. F4* scaling invariance: (A, B) ~ (u_A * A, u_B * B) for u_A, u_B in F4*.
  2. Circulant shift invariance: (A, B) ~ (x^s A, x^t B) mod (x^6 - lambda).
  3. For lambda = 1: dihedral reflection (j -> -j mod 6), Frobenius conjugation
     on F4, and their composition (adjoint A -> A^dagger).
     For lambda = 2: adjoint involution (A, B) -> (A^dagger, B^dagger) in
     F4[x]/(x^6 - lambda) (preserving lambda = 2 and Hermitian self-orthogonality).
  4. Block-swap symmetry A <-> B (preserving {0, 6, 12, 18} by 0<->6, 12<->18).
  5. Uniform coordinate shortening equivalence across the 24 coordinates:
     within each 6-coordinate circulant block, all 6 shortenings are
     equivalent under simultaneous circulant shift, reducing 24 coordinates
     to the 4 block-orbit representatives {0, 6, 12, 18}.
"""

import ctypes
from fractions import Fraction
from math import comb
import os
import subprocess
import tempfile

F4_MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
F4_CONJ = (0, 1, 3, 2)
F4_INV = (0, 1, 3, 2)

_C_BATCH_SRC = r"""
#include <stddef.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void weight_enum_23_one(const uint32_t *gx, const uint32_t *gz, uint32_t *cnt) {
    for (int i = 0; i <= 23; i++) cnt[i] = 0;
    cnt[0] = 1;
    uint32_t total = 1u << 22;
    uint32_t cx = 0, cz = 0;
    uint32_t gx0 = gx[0], gz0 = gz[0], gx1 = gx[1], gz1 = gz[1], gx2 = gx[2], gz2 = gz[2];
    for (uint32_t m = 0; m < total; m += 8) {
        if (m > 0) {
            int b = __builtin_ctz(m);
            cx ^= gx[b]; cz ^= gz[b];
            cnt[__builtin_popcount(cx | cz)]++;
        }
        cx ^= gx0; cz ^= gz0; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx1; cz ^= gz1; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx2; cz ^= gz2; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx1; cz ^= gz1; cnt[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; cnt[__builtin_popcount(cx | cz)]++;
    }
}

void weight_enum_23_batch(int n_codes, const uint32_t *gx_all, const uint32_t *gz_all, uint32_t *cnt_all) {
    #pragma omp parallel for schedule(dynamic, 8)
    for (int idx = 0; idx < n_codes; idx++) {
        weight_enum_23_one(gx_all + (size_t)idx * 22, gz_all + (size_t)idx * 22, cnt_all + (size_t)idx * 24);
    }
}
"""


def circ6_gram(a, lam):
    conj_l = F4_CONJ[lam]
    ad = [F4_CONJ[a[0]]] + [F4_MUL[conj_l][F4_CONJ[a[6 - j]]] for j in range(1, 6)]
    res = [0] * 6
    for i in range(6):
        ai = a[i]
        if not ai:
            continue
        for j in range(6):
            adj = ad[j]
            if not adj:
                continue
            p = F4_MUL[ai][adj]
            idx = i + j
            if idx >= 6:
                idx -= 6
                p = F4_MUL[p][lam]
            res[idx] ^= p
    return tuple(res)


def shift_circ6(a, s, lam):
    res = [0] * 6
    for i in range(6):
        ni = i + s
        v = a[i]
        if ni >= 6:
            ni -= 6
            v = F4_MUL[v][lam]
        res[ni] = v
    return tuple(res)


def reflect_circ6(a, lam):
    """Apply x -> x^-1 mod (x^6 - lambda) for lambda = 1."""
    assert lam == 1, "Standalone x -> x^-1 only preserves x^6 - 1"
    return tuple([a[0]] + [a[6 - j] for j in range(1, 6)])


def adjoint_circ6(a, lam):
    """Apply Hermitian adjoint A -> A^dagger in F4[x]/(x^6 - lambda), preserving lambda and Gram matrix."""
    conj_l = F4_CONJ[lam]
    return tuple([F4_CONJ[a[0]]] + [F4_MUL[conj_l][F4_CONJ[a[6 - j]]] for j in range(1, 6)])


def canon_circ6(a, lam):
    """Canonical representative of a single circulant under F4* scaling and x^s shift."""
    best = None
    for s in range(6):
        sh = shift_circ6(a, s, lam)
        for u in (1, 2, 3):
            scaled = tuple(F4_MUL[c][u] for c in sh)
            if best is None or scaled < best:
                best = scaled
    return best


def canon_pair(a, b, lam):
    """Canonicalize parent pair (A, B) under F4* scaling, shifts, swap, and self-orthogonality-preserving symmetries."""
    ca = canon_circ6(a, lam)
    cb = canon_circ6(b, lam)
    cands = [(ca, cb), (cb, ca)]
    if lam == 1:
        # Standalone Frobenius conjugation, dihedral reflection (x -> x^-1), and adjoint (A -> A^dagger) all preserve lambda=1
        fa = canon_circ6(tuple(F4_CONJ[x] for x in ca), lam)
        fb = canon_circ6(tuple(F4_CONJ[x] for x in cb), lam)
        ra = canon_circ6(reflect_circ6(ca, lam), lam)
        rb = canon_circ6(reflect_circ6(cb, lam), lam)
        ada = canon_circ6(adjoint_circ6(ca, lam), lam)
        adb = canon_circ6(adjoint_circ6(cb, lam), lam)
        cands.extend([(fa, fb), (fb, fa), (ra, rb), (rb, ra), (ada, adb), (adb, ada)])
    else:
        # For lambda=2, the adjoint (A, B) -> (A^dagger, B^dagger) preserves lambda=2 and Hermitian self-orthogonality
        ada = canon_circ6(adjoint_circ6(ca, lam), lam)
        adb = canon_circ6(adjoint_circ6(cb, lam), lam)
        cands.extend([(ada, adb), (adb, ada)])
    return min(cands)


def assert_hermitian_self_orthogonal_24(rows):
    """Explicit full 12x12 Hermitian Gram matrix check (G H G^dagger = 0 mod 2) on [24, 12]_4 parent."""
    assert len(rows) == 12
    for i in range(12):
        ri = rows[i]
        for j in range(i, 12):
            rj = rows[j]
            ip = 0
            for c in range(24):
                if ri[c] and rj[c]:
                    ip ^= F4_MUL[ri[c]][F4_CONJ[rj[c]]]
            assert ip == 0, f"Hermitian Gram matrix nonzero at ({i}, {j}): {ip}"


def build_four_circ_24(a, b, lam):
    conj_l = F4_CONJ[lam]
    ad = [F4_CONJ[a[0]]] + [F4_MUL[conj_l][F4_CONJ[a[6 - j]]] for j in range(1, 6)]
    bd = [F4_CONJ[b[0]]] + [F4_MUL[conj_l][F4_CONJ[b[6 - j]]] for j in range(1, 6)]
    rows = []
    for r in range(6):
        row = [0] * 24
        row[r] = 1
        for c in range(6):
            idx = c - r
            sa, sb = a[(idx + 6) % 6], b[(idx + 6) % 6]
            if idx < 0:
                sa, sb = F4_MUL[sa][lam], F4_MUL[sb][lam]
            row[12 + c] = sa
            row[18 + c] = sb
        rows.append(row)
    for r in range(6):
        row = [0] * 24
        row[6 + r] = 1
        for c in range(6):
            idx = c - r
            sad, sbd = ad[(idx + 6) % 6], bd[(idx + 6) % 6]
            if idx < 0:
                sad, sbd = F4_MUL[sad][lam], F4_MUL[sbd][lam]
            row[12 + c] = sbd
            row[18 + c] = sad
        rows.append(row)
    return rows


def f4_rows_to_xz(rows):
    res = []
    for row in rows:
        x = z = 0
        for i, c in enumerate(row):
            if c in (1, 2):
                x |= 1 << i
            if c in (2, 3):
                z |= 1 << i
        res.append((x, z))
    return res


def puncture_f4(rows, p_col):
    piv = next(i for i, r in enumerate(rows) if r[p_col] != 0)
    pv = rows[piv][p_col]
    inv_pv = F4_INV[pv]
    piv_row = rows[piv]
    out = []
    for i, r in enumerate(rows):
        if i == piv:
            continue
        cv = r[p_col]
        if cv != 0:
            sc = F4_MUL[cv][inv_pv]
            nr = [r[j] ^ F4_MUL[sc][piv_row[j]] for j in range(len(r))]
        else:
            nr = list(r)
        out.append(nr[:p_col] + nr[p_col + 1 :])
    return out


def has_wt_le2_24(xz_rows):
    s = []
    for x, z in xz_rows:
        wx, wz = x ^ z, x
        w2x, w2z = z, x ^ z
        if (x | z).bit_count() <= 2:
            return True
        s.append(((x, z), (wx, wz), (w2x, w2z)))
    for i in range(12):
        x1, z1 = s[i][0]
        for j in range(i + 1, 12):
            for x2, z2 in s[j]:
                xx, zz = x1 ^ x2, z1 ^ z2
                if (xx | zz).bit_count() <= 2:
                    return True
                for l in range(j + 1, 12):
                    for x3, z3 in s[l]:
                        if ((xx ^ x3) | (zz ^ z3)).bit_count() <= 2:
                            return True
    return False


def _krawtchouk_23():
    k23 = [[0] * 24 for _ in range(24)]
    for w in range(1, 24, 2):
        for j in range(0, 24, 2):
            s = 0
            for r in range(w + 1):
                if r <= j and (w - r) <= (23 - j):
                    t = comb(23 - j, w - r) * (3 ** (w - r)) * comb(j, r)
                    s += -t if (r & 1) else t
            k23[w][j] = s
    return k23


def _sturm_roots_above_3_7(P_t):
    from verify_certificates import poly_trim, poly_eval, sturm_chain, sign_variations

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
        return 0
    chain = sturm_chain(p)
    return sign_variations([poly_eval(s, Fraction(3, 7)) for s in chain]) - sign_variations(
        [poly_eval(s, Fraction(1)) for s in chain]
    )


def run_family_cutoff_tally():
    all_vecs = [tuple((idx >> (2 * i)) & 3 for i in range(6)) for idx in range(4096)]
    canon_parents = []
    for lam in (1, 2):
        grams = [circ6_gram(v, lam) for v in all_vecs]
        by_gram = {}
        for idx, g in enumerate(grams):
            by_gram.setdefault(g, []).append(idx)
        canon_a = [idx for idx, v in enumerate(all_vecs) if canon_circ6(v, lam) == v]
        seen = set()
        for idx_a in canon_a:
            ga = grams[idx_a]
            target = (ga[0] ^ 1, ga[1], ga[2], ga[3], ga[4], ga[5])
            for idx_b in by_gram.get(target, []):
                cp = canon_pair(all_vecs[idx_a], all_vecs[idx_b], lam)
                if cp not in seen:
                    seen.add(cp)
                    canon_parents.append((lam, cp[0], cp[1]))

    total_canon_reps = len(canon_parents) * 4
    no_wt2_codes = []
    for lam, a, b in canon_parents:
        rows = build_four_circ_24(a, b, lam)
        assert_hermitian_self_orthogonal_24(rows)
        xz = f4_rows_to_xz(rows)
        if has_wt_le2_24(xz):
            continue
        for col in (0, 6, 12, 18):
            p_rows = puncture_f4(rows, col)
            p_xz = f4_rows_to_xz(p_rows)
            no_wt2_codes.append(p_xz)

    n_codes = len(no_wt2_codes)
    gx_arr = (ctypes.c_uint32 * (n_codes * 22))()
    gz_arr = (ctypes.c_uint32 * (n_codes * 22))()
    cnt_arr = (ctypes.c_uint32 * (n_codes * 24))()
    for idx, p_xz in enumerate(no_wt2_codes):
        base = idx * 22
        for i, (x, z) in enumerate(p_xz):
            gx_arr[base + 2 * i] = x
            gz_arr[base + 2 * i] = z
            gx_arr[base + 2 * i + 1] = x ^ z
            gz_arr[base + 2 * i + 1] = x

    with tempfile.TemporaryDirectory() as td:
        c_path = os.path.join(td, "we_batch.c")
        so_path = os.path.join(td, "we_batch.so")
        with open(c_path, "w") as f:
            f.write(_C_BATCH_SRC)
        subprocess.check_call(
            ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", c_path, "-o", so_path],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        lib = ctypes.CDLL(so_path)
        lib.weight_enum_23_batch.argtypes = [
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_uint32),
            ctypes.POINTER(ctypes.c_uint32),
            ctypes.POINTER(ctypes.c_uint32),
        ]
        lib.weight_enum_23_batch(n_codes, gx_arr, gz_arr, cnt_arr)

    k23 = _krawtchouk_23()
    scale = 4 ** 11
    pass_a3_d3 = 0
    attaining_3_7 = 0
    below_3_7 = 0

    for idx in range(n_codes):
        off = idx * 24
        cnt = [cnt_arr[off + w] for w in range(24)]
        A_even = [(-1 if ((w // 2) & 1) else 1) * cnt[w] for w in range(0, 23, 2)]
        pure_3k_A = sum(A_even[m] * (3 ** (11 - m)) for m in range(12))
        if pure_3k_A <= 0:
            continue
        D_odd = []
        for m in range(12):
            w = 2 * m + 1
            s = sum(k23[w][j] * cnt[j] for j in range(0, 23, 2) if cnt[j])
            cp = s // scale
            sgn = -1 if (((w + 1) // 2) & 1) else 1
            D_odd.append(sgn * cp - 3 * A_even[m])
        pure_3k_D = sum(D_odd[m] * (3 ** (11 - m)) for m in range(12))
        if pure_3k_D != 0:
            continue
        pass_a3_d3 += 1
        cutoff_7k_D = sum(D_odd[m] * (7 ** (11 - m)) for m in range(12))
        if cutoff_7k_D >= 0:
            P_t = [D_odd[m] * (3 ** (11 - m)) for m in range(12)]
            P_prime_1 = sum(m * P_t[m] for m in range(1, 12))
            # Exact greatest-root test: P(q_bench) >= 0 AND 0 Sturm roots in (q_bench, 1) with P'(1) < 0
            if P_prime_1 < 0 and _sturm_roots_above_3_7(P_t) == 0:
                if cutoff_7k_D == 0:
                    attaining_3_7 += 1
                else:
                    below_3_7 += 1

    return {
        "total_canonical_parents": len(canon_parents),
        "total_canonical_representatives": total_canon_reps,
        "without_wt2_count": n_codes,
        "pass_A13_gt0_and_D13_eq0": pass_a3_d3,
        "attaining_floor_3_7": attaining_3_7,
        "below_3_7": below_3_7,
    }


if __name__ == "__main__":
    import time

    t0 = time.time()
    tally = run_family_cutoff_tally()
    dt = time.time() - t0
    print(f"Canonical Four-Circulant [24,12]_4 -> [23,11]_4 Integer Cutoff Tally ({dt:.2f}s):")
    for k, v in tally.items():
        print(f"  {k}: {v}")
