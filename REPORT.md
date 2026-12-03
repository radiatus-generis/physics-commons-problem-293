# PC-293 Technical Report: $\mathbb{F}_4$-Linear Stabilizer Codes ($n \le 27$) and the $q_* = 3/7$ Magic-State Distillation Threshold

## 1. $\mathbb{F}_4$ Symplectic Weight-Enumerator & Krawtchouk Formulation

We represent $n$-qubit Pauli operators (modulo phase) as pairs $(x, z) \in \mathbb{F}_2^n \times \mathbb{F}_2^n$ corresponding to $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ ($0 \leftrightarrow I$, $1 \leftrightarrow X$, $2 = \omega \leftrightarrow Y$, $3 = \omega^2 \leftrightarrow Z$). For $n = 2k + 1 \in \{21, 23, 25, 27\}$, an $[n, k]_4$ Hermitian self-orthogonal code $C \subset \mathbb{F}_4^n$ satisfies $\langle u, v \rangle_H = 0$ for all $u, v \in C$ (where $\langle u, v \rangle_H = 0$ iff both $\text{parity}((u_x \land v_z) \oplus (u_z \land v_x)) = 0$ and $\text{parity}((u_x \land v_x) \oplus (u_z \land (v_x \oplus v_z))) = 0$).

From the exact weight enumerator $C_w = |\{c \in C : \text{wt}(c) = w\}|$ ($w \in \{0, 2, \dots, 2k\}$, $|C| = 4^k$), the dual weight distribution $c_\perp(w)$ ($w \in \{1, 3, \dots, n\}$) is obtained via the quaternary Krawtchouk transform:
$$c_\perp(w) = 4^{-k} \sum_{j=0}^{n} K_n(w, j)\, C_j, \qquad K_n(w, j) = \sum_{r=0}^{w} (-1)^r 3^{w-r} \binom{n-j}{w-r} \binom{j}{r}.$$

Define the signed enumerators:
$$A_w = (-1)^{w/2} C_w \quad (w \text{ even}), \qquad B_w = \text{sgn}_n(w)\, c_\perp(w) \quad (w \text{ odd}),$$
where $\text{sgn}_n(w) = (-1)^{(w+1)/2}$ for $n \equiv 3 \pmod 4$ ($n = 23, 27$) and $\text{sgn}_n(w) = (-1)^{(w-1)/2}$ for $n \equiv 1 \pmod 4$ ($n = 21, 25$).

The distillation threshold polynomial in $u = q/3 \in [0, 1/3]$ is:
$$D(u) = \sum_{m=0}^{k} D_{2m+1}\, u^m, \qquad D_{2m+1} = B_{2m+1} - 3 A_{2m}.$$
A valid candidate requires:
1. $D(1/3) = 0$ (`valid`),
2. $D(1/9) \le 0$ (`d13_le0`, i.e. $D \le 0$ at $q = 1/3$), and
3. $D'(1/3) < 0$, with threshold $q_* = 3 u_*$ given by the root $u_* \in (0, 1/3)$ of $D(u)$.

Beating the 5-qubit Bravyi–Kitaev threshold $q_* = 3/7 \approx 0.428571429$ requires $D(1/7) > 0$ (`d17_gt0`) alongside $D(1/3) = 0$ and $D(1/9) \le 0$.

---

## 2. Exhaustive Four-Circulant $[24, 12]_4 \to [23, 11]_4$ Sweep

Using `stage3_f4_v3.c`, we performed an uncapped sweep over all $\lambda$-constacyclic four-circulant $[24, 12]_4$ Hermitian self-dual codes $G = \begin{pmatrix} I_6 & 0 & A & B \\ 0 & I_6 & B^\dagger & A^\dagger \end{pmatrix}$ ($A A^\dagger + B B^\dagger = I_6$), puncturing all four block-orbit columns $\{0, 6, 12, 18\}$. Exploiting exact $\mathbb{F}_4^*$ scaling symmetry $(uA, uB)$, block-swap symmetry $A \leftrightarrow B$, and conjugation symmetry $\lambda = 3 \leftrightarrow \lambda = 2$, we evaluated all 246,384 unique punctured codes passing the $\text{wt} \le 2$ pre-filter (with 36 pairs pre-filtered out across $\lambda \in \{1, 2\}$):

- **Global floor:** $q_* = 3/7 = 0.428571428571$ (no code strictly below $3/7$).
- **Extremal $q_* = 3/7$ candidate (`4circ24_L1_c0`):**
  - $d_C = 4$, $d_{C^\perp} = 3$, $q_* = 0.428571428571$
  - Weight enumerator:
    $$C_0=1,\; C_2=0,\; C_4=150,\; C_6=54,\; C_8=8100,\; C_{10}=5670,\; C_{12}=183222,$$
    $$C_{14}=182250,\; C_{16}=1425195,\; C_{18}=1646082,\; C_{20}=656100,\; C_{22}=87480.$$
- **Best $d_C \ge 6$ four-circulant code** (from the `wt <= 4` pre-filtered sweep, 212,544 checked): `4circ24_L1_c0` with $d_C = 6$, $d_{C^\perp} = 5$, $q_* = 0.738758734$ (and a $d_C = 8, d_{C^\perp} = 7$ code at $q_* = 0.805558479$).

---

## 3. Automorphism-Invariant Codes ($n = 21, 23, 25, 27$)

Piping 628 $\mathbb{F}_4[x]/(x^{b_i}-1)$ primary-component candidates from `gen_automorph.py` into `stage3_f4_v3 --stdin` yielded:

| $n$ | $d_C \ge 6$ (or $C_2=0, C_4\le 45$) count | Best $q_*$ | Representative |
|---:|---:|---:|---|
| 21 | 8 | `0.999999970` | `aut21_7x3` ($d_{C^\perp}=7$) |
| 23 | 101 | `0.428571429` | Golay-spectrum `aut23_23` / `aut23_15_5_3` ($C_6=0, C_8=1518, C_{10}=0, d_{C^\perp}=7, q_*=0.459181798$); $d_C=4$ hits `0.428571429` |
| 25 | 1 | `0.428571429` | `aut25_7x3_4` ($C_4=0, C_6=0, C_8=861, d_{C^\perp}=3, q_*=1.000000000$); $d_C=4$ hits `0.428571429` |
| 27 | 29 | `1.000000000` | `aut27_13_13_1` ($C_6=429, C_8=3510, C_{10}=9126, d_{C^\perp}=5$) |

---

## 4. Concatenated `[[25, 1, 9]]` Frontier Test, $n = 27$ Parity Obstruction, and OpenMP SA

1. **Exact `[[25, 1, 9]]` Bravyi–Kitaev code (`--seed-bk`):**
   Constructed from 5 disjoint `[[5, 1, 3]]` blocks on qubits `0..24` plus 2 outer `[[5, 1, 3]]` logical stabilizer rows, verified at startup with $d_C = 4$, $d_{C^\perp} = 9$, $q_* = 0.428571428571$.

2. **Parity obstruction for $n = 27$ extensions of `[[25, 1, 9]]`:**
   For $C_{25} = \text{[[25, 1, 9]]}$, $C_{25}^\perp = C_{25} \oplus \mathbb{F}_4 X_L^{\text{outer}}$ with odd $\text{wt}(X_L^{\text{outer}}) = 9$. Any 13th-row isotropic extension $v = c + a X_L^{\text{outer}} + b_{25} e_{25} + b_{26} e_{26}$ ($c \in C_{25}$) must have even weight:
   - If $a = 0$, $\text{wt}(b_{25}) + \text{wt}(b_{26})$ is even, forcing a weight-2 stabilizer on $\{25, 26\}$ ($d_C = 2$).
   - If $a \ne 0$, $\text{wt}(b_{25}) + \text{wt}(b_{26})$ is odd, leaving either qubit 25 or qubit 26 untouched ($d_{C^\perp} = 1$).
   Thus no 13th-row extension of `[[25, 1, 9]]` can simultaneously satisfy $d_C \ge 4$ and $d_{C^\perp} \ge 3$. (Similarly, replacing block 4 with a `[7, 3]_4` inner code yielded `best_q27 = 0.999806614`, and 5,000 random `[7, 3]_4` codes with $d_C \ge 4$ produced 0 codes with $D(1/\sqrt{7}) \ge 0$.)

3. **OpenMP L1-Guided Simulated Annealing Summary:**
   Across all 180s dual-thread SA runs in `v3` (using 50% minimum-weight isotropic perturbations from $C^\perp$, 50% full-row resamples, and `best_local` stagnation restarts), a total of **119,249** SA evaluations were performed across $n \in \{23, 25, 27\}$:
   - $n = 23$ from `best23_seed.txt` (`q_* = 3/7`): `23,655 + 23,768 = 47,423` steps, `best_q = 0.428571429` (`0` hits $< 3/7$).
   - $n = 25$ from `[[25, 1, 9]]` (`q_* = 3/7`): `5,931 + 5,874 = 11,805` steps, `best_q = 0.428571429` (`0` hits $< 3/7$).
   - Additional $n = 23, 25, 27$ SA runs (`v3_sa23_25`, `v3_sa27`, `v3_sa25_v2`, `v3_sa25_seed23`, `v3_sa27_seed23`, `v3_sa27_bk`): `60,021` steps, best $n=27$ reaching `q_* = 0.756324615`.
   - **Conclusion:** Zero $\mathbb{F}_4$-linear stabilizer codes in the explored $n \le 27$ families beat $q_* = 3/7$ (`stage3_hits.jsonl` empty; global best $q_* = 0.428571429$).
