# PC-293 Technical Report: Canonical Shortened Four-Circulant Sweep, $n=27$ Direct-Extension Parity Lemma, and Sampled $\mathbb{F}_4$-Linear Searches ($n \le 27$)

## 1. $\mathbb{F}_4$ Symplectic Weight-Enumerator & Exact Root Formulation

We represent $n$-qubit Pauli operators (modulo phase) as pairs $(x, z) \in \mathbb{F}_2^n \times \mathbb{F}_2^n$ corresponding to $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ ($0 \leftrightarrow I$, $1 \leftrightarrow X$, $2 = \omega \leftrightarrow Y$, $3 = \omega^2 \leftrightarrow Z$). For $n = 2k + 1 \in \{21, 23, 25, 27\}$, an $[n, k]_4$ Hermitian self-orthogonal code $C \subset \mathbb{F}_4^n$ satisfies $\langle u, v \rangle_H = 0$ for all $u, v \in C$.

From the exact weight enumerator $C_w = |\{c \in C : \text{wt}(c) = w\}|$ ($w \in \{0, 2, \dots, 2k\}$, $|C| = 4^k$), the dual weight distribution $c_\perp(w)$ ($w \in \{1, 3, \dots, n\}$) is obtained via the quaternary Krawtchouk transform:
$$c_\perp(w) = 4^{-k} \sum_{j=0}^{n} K_n(w, j)\, C_j, \qquad K_n(w, j) = \sum_{r=0}^{w} (-1)^r 3^{w-r} \binom{n-j}{w-r} \binom{j}{r}.$$

Define the signed enumerators:
$$A_w = (-1)^{w/2} C_w \quad (w \text{ even}), \qquad B_w = \text{sgn}_n(w)\, c_\perp(w) \quad (w \text{ odd}),$$
where $\text{sgn}_n(w) = (-1)^{(w+1)/2}$ for $n \equiv 3 \pmod 4$ ($n = 23, 27$) and $\text{sgn}_n(w) = (-1)^{(w-1)/2}$ for $n \equiv 1 \pmod 4$ ($n = 21, 25$).

In $u = q/3 \in [0, 1/3]$ (or $t = 3u = q \in [0, 1]$), the pure-input acceptance and distillation threshold polynomials are:
$$A(u) = \sum_{m=0}^{k} A_{2m}\, u^m, \qquad D(u) = \sum_{m=0}^{k} D_{2m+1}\, u^m, \qquad D_{2m+1} = B_{2m+1} - 3 A_{2m}.$$
A valid distillation candidate strictly requires:
1. **Positive pure-input acceptance:** $A(1/3) > 0$ (`a3_gt0`),
2. **Fixed point at pure $T$-state:** $D(1/3) = 0$ (`valid = a3_gt0 && (D(1/3) == 0)`),
3. **Sub-threshold behavior at $q = 1/3$:** $D(1/9) \le 0$ (`d13_le0`), and
4. **Root isolation & exact greatest-root test on $(0, 1)$:** After deflating exact integer roots at $t = 1$ and $t = 0$ from $P(t) = 3^k D(t/3) \in \mathbb{Z}[t]$, `stage3_f4_v3.c` computes a **numerical** `long double` Sturm greatest-root estimate in $(0, 1)$, while every **certified** threshold ($q_* = 3/7$ for `4circ24_L1_c0` and `submission/code.json`) and family-wide floor claim (`family_cutoff_tally.py`, `verify_repo.py`, `verify_certificates.py`) enforces the **exact greatest-root test**: requiring $P(q_{\text{bench}}) = 0$ (or $P(q_{\text{bench}}) > 0$ for strict improvement) **AND** $0$ exact `Fraction` Sturm roots in $(q_{\text{bench}}, 1)$ with $P'(1) < 0$ (and $P(1-\epsilon) > 0$ immediately below $t=1$). Checking positivity of the difference polynomial $D(p)$ at a single point or at the benchmark endpoint $q_{\text{bench}}$ alone is **insufficient** without ruling out roots in $(q_{\text{bench}}, 1)$, because a polynomial with $P(q_{\text{bench}}) > 0$ and $P'(1) < 0$ can still cross zero an even number of times in $(q_{\text{bench}}, 1)$, leaving the greatest root strictly above $q_{\text{bench}}$.

Beating the 5-qubit Bravyi–Kitaev threshold $q_* = 3/7 \approx 0.428571428571$ (Kalra and Prakash, Section 3.1 and Eq. (3.4)) requires $P(3/7) > 0$ with $0$ Sturm roots in $(3/7, 1)$ and $P'(1) < 0$ alongside $A(1/3) > 0$, $D(1/3) = 0$, and $D(1/9) \le 0$.

---

## 2. Canonical Shortened Four-Circulant $[24, 12]_4 \to [23, 11]_4$ Exhaustive Sweep

Using `stage3_f4_v3.c`, we performed an uncapped exhaustive sweep over $\lambda$-constacyclic four-circulant $[24, 12]_4$ Hermitian self-dual codes $G = \begin{pmatrix} I_6 & 0 & A & B \\ 0 & I_6 & B^\dagger & A^\dagger \end{pmatrix}$ ($A A^\dagger + B B^\dagger = I_6$; Harada 2024, `arXiv:2401.15265`), puncturing all four block-orbit columns $\{0, 6, 12, 18\}$. In `stage3_f4_v3.c`, exploiting $\mathbb{F}_4^*$ scaling $(uA, uB)$, block-swap $A \leftrightarrow B$, and conjugation $\lambda = 3 \leftrightarrow \lambda = 2$ visited **246,384 distinct coordinate-labelled spans** (distinct $\mathbb{F}_2$-linear symplectic subspaces in canonical GF(2) RREF before quotienting by circulant shifts, dihedral reflection, and $\mathbb{F}_4$-monomial equivalences; 36 coordinate-labelled parent pairs with $\text{wt} \le 2$ pre-filtered out across $\lambda \in \{1, 2\}$).

To provide a fast, deterministic, from-scratch integer cutoff tally (`family_cutoff_tally.py`, invoked by `verify_certificates.py`), we apply the full exact monomial/permutation equivalence relation:
1. **$\mathbb{F}_4^*$ scaling invariance:** $(A, B) \sim (u_A A, u_B B)$ for $u_A, u_B \in \mathbb{F}_4^*$.
2. **Circulant shift invariance:** $(A, B) \sim (x^s A, x^t B) \pmod{x^6 - \lambda}$.
3. **Conjugate / adjoint / reflection symmetries:** for $\lambda = 1$, dihedral reflection ($x \mapsto x^{-1}$), Frobenius conjugation on $\mathbb{F}_4$, and their composition (adjoint $A \mapsto A^\dagger$); for $\lambda = 2$, the adjoint involution $(A, B) \mapsto (A^\dagger, B^\dagger)$ in $\mathbb{F}_4[x]/(x^6 - \lambda)$ (preserving $\lambda = 2$ and Hermitian self-orthogonality; standalone $x \mapsto x^{-1}$ is omitted at $\lambda = 2$).
4. **Block-swap symmetry:** $A \leftrightarrow B$ (permuting $\{0, 6, 12, 18\}$ via $0 \leftrightarrow 6$, $12 \leftrightarrow 18$).
5. **Uniform 24-coordinate shortening equivalence:** within each 6-coordinate circulant block, all 6 shortenings are equivalent under simultaneous circulant shift, reducing all 24 coordinates to the 4 block-orbit representatives $\{0, 6, 12, 18\}$.

Every $[24, 12]_4$ canonical parent representative passes an explicit **full $12 \times 12$ Hermitian Gram matrix check** ($G H G^\dagger = 0 \pmod 2$) **before shortening**. Under this equivalence relation and the no-weight-two-word filter (using the canonical $M_3$-preserving stabilizer signs $s(P) = (-1)^{\text{wt}(P)/2}$ and logical $T$-axis decoding), the exact reproducible integer cutoff tally is:
- **Total canonical parent pairs:** `355` (`107` at $\lambda = 1$ and `248` at $\lambda = 2$; `1,420` canonical shortened representatives across $\{0, 6, 12, 18\}$)
- **Canonical shortened representatives without weight-two words:** `1,412`
- **Passing $A(1/3) > 0$ and $D(1/3) = 0$:** `380`
- **Attaining the global floor $q_* = 3/7$:** `4`
- **With $q_* < 3/7$:** `0`

- **Global floor of this family:** $q_* = 3/7$ (certified by exact rational/integer root counting in `verify_certificates.py`, `family_cutoff_tally.py`, and `verify_repo.py`; no code in this family has $q_* < 3/7$).
- **Extremal $q_* = 3/7$ equality witness (`4circ24_L1_c0`, saved in `best23_seed.txt` and `certificates/cutoff_sign_certificate.json`):**
  - Logical $T$-axis operators ($n = 23 \equiv -1 \pmod{6}$, where $M_3^{\otimes n}$ acts as $M_3^{-1} = M_3^2$ and swaps $\bar{Y} \leftrightarrow \bar{Z}$ relative to physical $(Y, Z)$ words): $\bar{X} = +IXIXIIIIIIIIIIIIIXIIIII$, $\bar{Z} = +IYIYIIIIIIIIIIIIIYIIIII$ (positive physical $Y$ word), and $\bar{Y} = i\bar{X}\bar{Z} = +IZIZIIIIIIIIIIIIIZIIIII$ (positive physical $Z$ word). `verify_certificates.py` explicitly verifies $i\bar{X}\bar{Z} = \bar{Y}$ with full phase tracking $(i)^{\text{phase} \pmod{4}}$, enumerates all $2^{22}$ elements of the signed stabilizer group $S$ and all 4 signed logical cosets ($S, \bar{X}S, \bar{Y}S, \bar{Z}S$), confirms $s(g) = +1$ on valid codewords, and matches $A(u), B_X(u), B_Y(u), B_Z(u), D(u)$ directly against the integer certificate.
  - $A(1/3) = 32768/81 > 0$ ($3^{11} A(1/3) = 71663616$), $d_C = 4$, logical distance $d_{\text{logical}} = 3$ (full dual minimum weight $3$), exact integer cutoff $7^{11} D(1/7) = 0$, $P(1) = 0$ and $P'(1) = -107495424 < 0$ (proving $q = 1$ is a simple root, so $P(q) > 0$ immediately below $q = 1$), $0$ Sturm roots in $(3/7, 1)$, exact $q_* = 3/7$ (with $D(u) > 0$ on $q_*/3 < u < 1/3$ for $u = q/3$).
  - Weight enumerator:
    $$C_0=1,\; C_2=0,\; C_4=150,\; C_6=54,\; C_8=8100,\; C_{10}=5670,\; C_{12}=183222,$$
    $$C_{14}=182250,\; C_{16}=1425195,\; C_{18}=1646082,\; C_{20}=656100,\; C_{22}=87480.$$
- **Best $d_C \ge 6$ four-circulant code** (from the `wt <= 4` pre-filtered sweep, `212,544` coordinate-labelled spans visited): `4circ24_L1_c0` with $d_C = 6$, logical distance $d_{\text{logical}} = 5$, numerical C Sturm root estimate $q_* \approx 0.738758734$ (and a $d_C = 8, d_{\text{logical}} = 7$ code at numerical $q_* \approx 0.805558479$).

---

## 3. Sampled Automorphism-Invariant Search ($n \in \{21, 23, 25, 27\}$) & Canonical Pure-Input Obstruction at $n = 21, 27$

*(Scope: **sampled search** using `gen_automorph.py sweep --seed 202604`.)*

Piping 773 replayable $\mathbb{F}_4[x]/(x^{b_i}-1)$ primary-component candidates (`automorph_bases.txt`, representing **633 distinct coordinate-labelled spans**—distinct $\mathbb{F}_2$-linear symplectic subspaces in canonical GF(2) RREF before coordinate-permutation or $\mathbb{F}_4$-monomial quotienting—across $n \in \{21, 23, 25, 27\}$) into `stage3_f4_v3 --stdin` — with strict block-rotation closure verified for all 773 bases by `verify_repo.py`, mandatory $A(1/3) > 0$, and numerical C Sturm greatest-root isolation — yielded:

| $n$ | Valid thresholded $d_C \ge 6$ (or $C_2=0, C_4\le 45$) count | Best valid $q_*$ | Representative |
|---:|---:|---:|---|
| 21 | 0 | `None` (no valid root $< 1$) | All 62 `aut21_7x3` candidates have $A(1/3)=0$ (zero pure-input acceptance; previous `0.999999970` was a grid/precision artifact) |
| 23 | 87 | `3/7` (numerical `0.428571429`) | Golay-spectrum `aut23_15_5_3` / `aut23_23` ($C_6=0, C_8=1518, C_{10}=0, d_{\text{logical}}=7$, numerical $q_* \approx 0.459181798$); $d_C=4$ hits $3/7$ |
| 25 | 1 | `3/7` (numerical `0.428571429`) | `aut25_5x5` ($C_4=15, C_6=0, C_8=525, d_{\text{logical}}=7$, numerical $q_* \approx 0.690976514$); $d_C=4$ hits $3/7$ |
| 27 | 0 | `None` (no valid root $< 1$) | All 63 `aut27_13_13_1` candidates have $A(1/3)=0$ (no valid threshold $< 1$; previous `1.000000000` removed) |

**Canonical length restriction & pure-input obstruction at $n = 21$ and $n = 27$:** Under the canonical $M_3$-preserving sign convention $s(P) = (-1)^{\text{wt}(P)/2}$ and logical $T$-axis decoding (Kalra and Prakash, Section 3.1 and Eq. (3.4)), valid $T$-type magic-state distillation requires positive pure-input acceptance $A(1/3) = |S| \cdot \text{Tr}(\Pi |T\rangle\langle T|^{\otimes n}) > 0$, fixed-point condition $D(1/3) = 0$, and $D(u) > 0$ on the high-purity interval $q_*/3 < u < 1/3$ in the coordinate $u = q/3$ (equivalently $P(q) > 0$ immediately below $q = 1$, which is justified by $P'(1) < 0$ whenever $q = 1$ is a simple root, i.e. $P(1) = 0$ and $P'(1) \neq 0$). This imposes the **necessary pure-input length condition $n \equiv \pm 1 \pmod{6}$** (odd $n$ with $3 \nmid n$ so $M_3^{\otimes n}$ acts non-trivially of order $3$ on the logical qubit): for $n \equiv +1 \pmod{6}$ (e.g., $n = 25$), $M_3^{\otimes n}$ acts as $+M_3$ with standard logical orientation $(\bar{X}, \bar{Y}, \bar{Z})$ aligned with physical $(X, Y, Z)$ words ($i\bar{X}\bar{Z} = +\bar{Y}$); for $n \equiv -1 \pmod{6}$ (e.g., $n = 23$), $M_3^{\otimes n}$ acts as $M_3^{-1} = M_3^2$, swapping $\bar{Y} \leftrightarrow \bar{Z}$ relative to physical $(Y, Z)$ words. Consistent with $n \equiv \pm 1 \pmod{6}$, across all 62 canonical $n = 21$ bases (`aut21_7x3`) and all 63 canonical $n = 27$ bases (`aut27_13_13_1`) in `automorph_bases.txt` (both $n \equiv 3 \pmod{6}$), exact integer evaluation confirms $A(1/3) = 0$ (the pure $|T\rangle^{\otimes n}$ state has zero projection onto the code space, $\langle T^{\otimes n} | \Pi | T^{\otimes n} \rangle = 0$). Furthermore, in deterministic $n = 27$ SA (`--seed 20260401`), no code satisfies $A(1/3) > 0$, $D(1/3) = 0$, and $P'(1) < 0$ with $q_* < 1$ (either $A(1/3) = 0$ or $P'(1) \ge 0$ at $q = 1$). Thus, pure-input acceptance is obstructed for these canonical $n = 21, 27$ families.

---

## 4. Concatenated `[[25, 1, 9]]` Frontier Test, $n = 27$ Direct-Extension Parity Lemma, and Sampled OpenMP SA

1. **Exact `[[25, 1, 9]]` Bravyi–Kitaev code (`--seed-bk`, `submission/code.json`):**
   Constructed from 5 disjoint `[[5, 1, 3]]` blocks on qubits `0..24` plus 2 outer `[[5, 1, 3]]` logical stabilizer rows, certified in `verify_repo.py` and `verify_certificates.py` with $A(1/3) > 0$, $d_C = 4$, **logical distance** $d_{\text{logical}} = \min_{v \in C_{25}^\perp \setminus C_{25}} \text{wt}(v) = 9$ (contrasted with the **full dual minimum weight** $d(C_{25}^\perp) = 4$), and exact $q_* = 3/7$.

2. **Parity Lemma for direct extensions of the fixed padded `[[25, 1, 9]]` code to $n = 27$:**
   As proved in `README.md`, for the fixed padded code $C_{25} = \text{[[25, 1, 9]]}$ embedded on qubits $\{0, \dots, 24\}$, no 13th-row isotropic extension $C_{27} = C_{25} \oplus \mathbb{F}_4 v$ can simultaneously satisfy $d_C \ge 4$ and $d_{C^\perp} \ge 3$ (the $a=0$ branch forces $d_C \le 2$, while $a \ne 0$ forces $d_{C^\perp} = 1$). Similarly, 200 random $[25, 12]_4$ isotropic seeds and 50 random $[27, 13]_4$ isotropic seeds (**sampled search**) produced $0$ hits with $D(1/\sqrt{7}) > 0$ (or $D(1/7) > 0$).

3. **Sampled OpenMP L1-Guided Simulated Annealing (`stage3_f4_v3.c`):**
   *(Scope: **sampled search** using 50% `sample_sparse_nullspace_combo_perturbation`—a heuristic lowest-weight even-weight vector among 1-term, 2-term, and 64 random 3-term XOR combinations of a nullspace basis of $C^\perp$ with no strict weight bound—50% full-row isotropic resamples, and `best_local` stagnation restarts.)*

   - **Historical Diagnostic Archived 180s SA Runs (`logs/v3_sa*.log`, earlier pre-`a3_gt0` numerical sweeps; no individual per-proposal records retained):**
     | Log file | $n$ | Thread 0 evals | Thread 1 evals | Total objective evals | Best numerical $q_*$ (historical diagnostic) |
     |---|---:|---:|---:|---:|---:|
     | `logs/v3_sa23_37.log` | 23 | 23,655 | 23,768 | 47,423 | `0.428571429` |
     | `logs/v3_sa25_bk.log` | 25 | 5,931 | 5,874 | 11,805 | `0.428571429` |
     | `logs/v3_sa23_25.log` | 23 / 25 | 22,895 | 5,792 | 28,687 | `0.711997866` / `1.000000000` |
     | `logs/v3_sa25_seed23.log` | 25 | 5,900 | 5,873 | 11,773 | `1.000000000` |
     | `logs/v3_sa25_v2.log` | 25 | 5,882 | 5,906 | 11,788 | `1.000000000` |
     | `logs/v3_sa27_bk.log` | 27 | 1,452 | 1,458 | 2,910 | `0.999806614` *(historical diagnostic, pre-`a3_gt0`)* |
     | `logs/v3_sa27.log` | 27 | 1,469 | 1,460 | 2,929 | `1.000000000` |
     | `logs/v3_sa27_seed23.log` | 27 | 1,471 | 1,463 | 2,934 | `0.756324615` *(historical diagnostic, pre-`a3_gt0`)* |
     | **Total (archived aggregates)** | | | | **120,249** | `0.428571429` |

     *(Scope limitation: `logs/v3_sa*.log` were produced by earlier pre-`a3_gt0` numerical sweeps and retain only per-thread aggregate evaluation counts and best numerical scores, without individual per-proposal trajectories; no validation claims beyond those aggregate counts and scores are drawn from them. In particular, the finite $n=27$ values `0.999806614` and `0.756324615` are historical diagnostics only and do not represent valid $A(1/3) > 0, D(1/3) = 0$ thresholds.)*

   - **Deterministic SA Replay Check (`--seed 20260401`, with mandatory `a3_gt0`, separating objective evaluations from distinct coordinate-labelled spans):**
     - $n = 23$ (`--skip-4circ --seed 20260401 --steps 5000`): `10,000` objective evaluations (`5,000` + `5,000`), `2,434` (`tid=0`) and `2,413` (`tid=1`) distinct coordinate-labelled spans per thread, `best_q = 0.428571429` (`0` hits $< 3/7$).
     - $n = 25$ (`--skip-4circ --seed-bk --seed 20260401 --steps 1500`): `3,000` objective evaluations (`1,500` + `1,500`), `754` (`tid=0`) and `735` (`tid=1`) distinct coordinate-labelled spans per thread, `best_q = 0.428571429` (`0` hits $< 3/7$).
     - $n = 27$ (`--skip-4circ --seed-from-23 --seed 20260401 --steps 500`): `1,000` objective evaluations (`500` + `500`), `242` (`tid=0`) and `229` (`tid=1`) distinct coordinate-labelled spans per thread, `best_q = 1.000000000` (`0` hits $< 3/7$, consistent with the canonical $n=27$ pure-input obstruction).

   - **Conclusion:** Zero $\mathbb{F}_4$-linear stabilizer codes in the canonical shortened four-circulant $[23, 11]_4$ sweep or the sampled $n \in \{21, 23, 25, 27\}$ automorphism/SA searches beat $q_* = 3/7$ (`stage3_hits.jsonl` not created / 0 hits; global best $q_* = 3/7 = 0.428571428571$).

---

## 5. References & Sources

- **OpenRSI-Foundation PC-293 task & verifier:** `PC-000293/task.md` and `commons_founding.json` (<https://openrsi.foundation/openrsi-physics/#commons/p/PC-293>); submission instructions `join.txt` (<https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt>).
- **GF(4) stabilizer codes:** A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum error correction via codes over GF(4)*, IEEE Trans. Inform. Theory 44(4), 1369–1387 (1998), <https://arxiv.org/abs/quant-ph/9608006>.
- **Quantum erasure channel codes:** M. Grassl, T. Beth, and T. Pellizzari, *Codes for the quantum erasure channel*, Phys. Rev. A 56, 33–38 (1997), <https://arxiv.org/abs/quant-ph/9610042>.
- **Five-qubit threshold & concatenated `[[25, 1, 9]]` code:** S. Bravyi and A. Kitaev, *Universal quantum computation with ideal Clifford gates and noisy ancillas*, Phys. Rev. A 71, 022316 (2005), <https://arxiv.org/abs/quant-ph/0403025> (§V after Eq. (23) and Fig. 2).
- **Four-circulant Hermitian self-dual codes over $\mathbb{F}_4$:** M. Harada, *A method for constructing quaternary Hermitian self-dual codes and an application to quantum codes*, Des. Codes Cryptogr. 92, 2927–2948 (2024), <https://arxiv.org/abs/2401.15265>.
- **Magic-state distillation & signed weight enumerators:**
  - B. W. Reichardt, *Quantum universality from magic states distillation applied to CSS codes*, Quantum Inf. Process. 4, 251–264 (2005), <https://arxiv.org/abs/quant-ph/0411036>.
  - P. Rall, *Signed quantum weight enumerators characterize qubit magic state distillation*, <https://arxiv.org/abs/1702.06990> (2017).
  - A. R. Kalra and S. Prakash, *Invariant Theory, Magic State Distillation, and Bounds on Classical Codes*, <https://arxiv.org/abs/2501.10163> (2025/2026), Section 3.1 and Eq. (3.4) (T-type magic-state distillation threshold criterion / pure-input acceptance condition and canonical length restriction).
  - M. Zurel, S. Jana, and N. de Silva, *High-threshold magic state distillation with quantum quadratic residue codes*, Quantum Sci. Technol. 11, 045052 (2026), <https://arxiv.org/abs/2603.18560>.
  - Open Quantum Problems, Problem A40: <https://openquantumproblems.com/p/A40>.
