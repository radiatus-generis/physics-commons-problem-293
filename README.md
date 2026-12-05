# PC-293: Canonical Shortened Four-Circulant Sweep & $n=27$ Direct-Extension Parity Lemma

Reproduction package for the **canonical shortened (punctured) four-circulant $[24, 12]_4 \to [23, 11]_4$ exhaustive sweep** (covering **shortenings of parents without weight-two words**, using the **canonical $M_3$-preserving stabilizer signs** $s(P) = (-1)^{\text{wt}(P)/2}$ and the **corresponding logical $T$-axis decoding**, establishing $q_* = 3/7$ as the exact floor of that family), the **$n=27$ direct-extension parity lemma** for the fixed padded $[[25, 1, 9]]$ Bravyi–Kitaev code, and **sampled** $\mathbb{F}_4$-linear stabilizer searches (`gen_automorph.py` and OpenMP simulated annealing in `stage3_f4_v3.c`, whose C-based `long double` Sturm root solver provides **numerical** root estimates while all **certified** thresholds are verified with exact rational/integer root counting in `verify_repo.py`, `verify_certificates.py`, and `family_cutoff_tally.py`) across $n \in \{21, 23, 25, 27\}$.

## Logical Pauli Assignment & Signed Coset Replay (`4circ24_L1_c0`)

For canonical $M_3$-preserving codes ($s(P) = (-1)^{\text{wt}(P)/2}$), pure-input acceptance requires $n \equiv \pm 1 \pmod{6}$ (since $n$ must be odd and $3 \nmid n$ so $M_3^{\otimes n}$ acts non-trivially of order $3$ on the logical qubit):
- **$n \equiv +1 \pmod{6}$** (e.g., $n = 25$): $M_3^{\otimes n}$ acts as $+M_3$, preserving the standard orientation $(\bar{X}, \bar{Y}, \bar{Z})$ aligned with physical $(X, Y, Z)$ words ($i\bar{X}\bar{Z} = +\bar{Y}$).
- **$n \equiv -1 \pmod{6}$** (e.g., $n = 23$, `4circ24_L1_c0` in `certificates/cutoff_sign_certificate.json`): $M_3^{\otimes n}$ acts as $M_3^{-1} = M_3^2$, swapping $\bar{Y} \leftrightarrow \bar{Z}$ relative to physical $(Y, Z)$ words. For `4circ24_L1_c0`, the logical $T$-axis operators are:
  - $\bar{X} = +IXIXIIIIIIIIIIIIIXIIIII$ (weight 3 on qubits $\{1, 3, 17\}$),
  - $\bar{Z} = +IYIYIIIIIIIIIIIIIYIIIII$ (positive physical $Y$ word),
  - $\bar{Y} = i \bar{X} \bar{Z} = +IZIZIIIIIIIIIIIIIZIIIII$ (positive physical $Z$ word, since $(+X^{\otimes 3})(+Y^{\otimes 3}) = (-i) Z^{\otimes 3}$ and multiplying by $i$ gives $+Z^{\otimes 3}$).

`verify_certificates.py` explicitly computes $i \bar{X} \bar{Z}$ with full phase tracking $(i)^{\text{phase} \pmod{4}}$, verifies equality with $\bar{Y}$ (and stabilizer-coset equivalence), checks pairwise anti-commutation and commutation with all 22 signed stabilizer generators, enumerates all $2^{22}$ elements of the signed stabilizer group $S$ and all 4 signed logical cosets ($S, \bar{X}S, \bar{Y}S, \bar{Z}S$), confirms every element of $S$ has sign $+1$ on valid codewords ($s(I) = +1$, $s(g) = (-1)^{\text{wt}(g)/2}$), and verifies $A(u), B_X(u), B_Y(u), B_Z(u)$, and $D(u)$ directly from the signed coset enumerators against the integer cutoff certificate ($P(3/7) = 0$, $3^{11} A(1/3) = 71663616 > 0$, $P(1) = 0$, $P'(1) = -107495424 < 0$, $0$ Sturm roots in $(3/7, 1)$, so $D(u) > 0$ on $q_*/3 < u < 1/3$ with $u = q/3$).

## Family-Wide Symmetry Reduction & Reproducible Integer Cutoff Tally

`family_cutoff_tally.py` (invoked automatically by `verify_certificates.py`) reproduces the full canonical shortened four-circulant $[24, 12]_4 \to [23, 11]_4$ sweep from scratch using exact integer/`Fraction` arithmetic under the following exact monomial/permutation equivalence relation:
1. **$\mathbb{F}_4^*$ scaling invariance:** $(A, B) \sim (u_A A, u_B B)$ for $u_A, u_B \in \mathbb{F}_4^*$.
2. **Circulant shift invariance:** $(A, B) \sim (x^s A, x^t B) \pmod{x^6 - \lambda}$.
3. **Conjugate / adjoint / reflection symmetries:**
   - For $\lambda = 1$: dihedral reflection ($x \mapsto x^{-1}$), Frobenius conjugation on $\mathbb{F}_4$, and their composition (adjoint $A \mapsto A^\dagger$).
   - For $\lambda = 2$: adjoint involution $(A, B) \mapsto (A^\dagger, B^\dagger)$ in $\mathbb{F}_4[x]/(x^6 - \lambda)$ (which preserves $\lambda = 2$ and Hermitian self-orthogonality; standalone $x \mapsto x^{-1}$ maps $\lambda = 2 \leftrightarrow \lambda = 3$ and is omitted from the $\lambda = 2$ generator set).
4. **Block-swap symmetry:** $A \leftrightarrow B$ (permuting $\{0, 6, 12, 18\}$ via $0 \leftrightarrow 6$, $12 \leftrightarrow 18$).
5. **Uniform 24-coordinate shortening equivalence:** within each 6-coordinate circulant block, all 6 shortenings are equivalent under simultaneous circulant shift, reducing all 24 coordinates of a parent to the 4 block-orbit representatives $\{0, 6, 12, 18\}$.

Every $[24, 12]_4$ canonical parent representative passes an explicit **full $12 \times 12$ Hermitian Gram matrix check** ($G H G^\dagger = 0 \pmod 2$ across all 12 generators) **before shortening**. Applying the no-weight-two-word filter to the parent $[24, 12]_4$ codes yields the exact reproducible integer cutoff tally:
- **Total canonical parent pairs:** `355` (`107` at $\lambda = 1$ and `248` at $\lambda = 2$; `1,420` canonical shortened representatives across $\{0, 6, 12, 18\}$)
- **Shortened representatives without weight-two words:** `1,412`
- **Passing $A(1/3) > 0$ and $D(1/3) = 0$:** `380`
- **Attaining the global floor $q_* = 3/7$:** `4`
- **With $q_* < 3/7$:** `0`

**Exact Greatest-Root Test:** Any claimed improvement over the benchmark $q_{\text{bench}} = 3/7$ (or equality at $q_{\text{bench}}$) is required to satisfy the **exact greatest-root test**: $P(q_{\text{bench}}) = 0$ (for equality) or $P(q_{\text{bench}}) > 0$ (for strict improvement) **AND** $0$ exact `Fraction` Sturm roots in $(q_{\text{bench}}, 1)$ with **$P(q) > 0$ immediately below $q = 1$** (equivalently, $D(u) > 0$ on the high-purity interval $q_*/3 < u < 1/3$ in the coordinate $u = q/3$). Because $q = 1$ is a **simple root** in both certified classes—verified algebraically via $P(1) = 0$ and $P'(1) \neq 0$ (`P'(1) = -107495424 < 0` for `4circ24_L1_c0` and `P'(1) = -286654464 < 0` for `[[25, 1, 9]]`)—the first-order expansion $P(q) = P'(1)(q - 1) + O((q - 1)^2)$ rigorously justifies the $P'(1) < 0$ shortcut for $P(q) > 0$ immediately below $q = 1$. Checking positivity of $D(u)$ at a single point or at $q_{\text{bench}}/3$ alone is **insufficient** without ruling out roots in $(q_{\text{bench}}, 1)$, because a polynomial with $P(q_{\text{bench}}) > 0$ and $P'(1) < 0$ can still have an even number of roots in $(q_{\text{bench}}, 1)$, which would place the true greatest root $q_*$ strictly above $q_{\text{bench}}$.

*(Note: In `stage3_f4_v3.c`, `246,384` is the unquotiented count of **distinct coordinate-labelled spans visited**—distinct $\mathbb{F}_2$-linear symplectic subspaces in canonical GF(2) RREF before quotienting by circulant shifts, dihedral reflection, and $\mathbb{F}_4$-monomial equivalences—not a count of inequivalent codes.)*

## Build

```bash
gcc -O3 -march=native -fopenmp -Wall -Wextra stage3_f4_v3.c -o stage3_f4_v3 -lm
```

## Parity Lemma (Direct 13th-Row Extension of the Fixed Padded `[[25, 1, 9]]` Code)

**Lemma.** Let $C_{25} \subset \mathbb{F}_4^{25}$ be the $[25, 12]_4$ Hermitian self-orthogonal stabilizer code of the concatenated $[[25, 1, 9]]$ Bravyi–Kitaev code, embedded into $\mathbb{F}_4^{27}$ on qubits $\{0, \dots, 24\}$ (padded with $I$ on qubits $\{25, 26\}$). No $[27, 13]_4$ Hermitian self-orthogonal direct extension $C_{27} = C_{25} \oplus \mathbb{F}_4 v$ can simultaneously satisfy $d_C \ge 4$ and $d_{C^\perp} \ge 3$.

**Proof.**
1. Since $C_{25}$ is Hermitian self-orthogonal of dimension $12$ in $\mathbb{F}_4^{25}$ (with stabilizer minimum weight $d_{C_{25}} = 4$, which is also the **full dual minimum weight** $d(C_{25}^\perp) = 4$), its Hermitian dual is $C_{25}^\perp = C_{25} \oplus \mathbb{F}_4 L$, where $L \in C_{25}^\perp \setminus C_{25}$ is a logical representative of odd weight (**logical distance** $d_{\text{logical}} = \min_{v \in C_{25}^\perp \setminus C_{25}} \text{wt}(v) = 9$, distinct from the full dual minimum weight of $4$, and every element of $C_{25}$ has even weight since $\langle c, c \rangle_H = 0 \iff 2 \mid \text{wt}(c)$).
2. Any 13th generator $v \in \mathbb{F}_4^{27}$ orthogonal to $C_{25}$ restricts on $\{0, \dots, 24\}$ to $C_{25}^\perp$, so
   $$v = c + a L + b_{25} e_{25} + b_{26} e_{26}, \qquad c \in C_{25},\; a, b_{25}, b_{26} \in \mathbb{F}_4.$$
3. Because $\langle c, aL \rangle_H = 0$, the number of coordinates where $c_i$ and $(aL)_i$ are distinct nonzero elements of $\mathbb{F}_4$ is even (as $\sum_i (c_i \overline{aL}_i + \overline{c}_i aL_i) = 0$ in $\mathbb{F}_2$), so $\text{wt}(c + aL) \equiv \text{wt}(c) + \text{wt}(aL) \equiv \text{wt}(aL) \pmod 2$.
4. Self-orthogonality $\langle v, v \rangle_H = 0$ requires $\text{wt}(v) \equiv 0 \pmod 2$:
   - **If $a = 0$:** $\text{wt}(b_{25}) + \text{wt}(b_{26})$ must be even. Since $v \notin C_{25}$, $(b_{25}, b_{26}) \ne (0, 0)$, forcing $b_{25} \ne 0$ and $b_{26} \ne 0$. Then $v - c = b_{25} e_{25} + b_{26} e_{26} \in C_{27}$ has weight $2$, so $d_C \le 2 < 4$.
   - **If $a \ne 0$:** $\text{wt}(aL)$ is odd, forcing $\text{wt}(b_{25}) + \text{wt}(b_{26}) = 1$. Thus one coordinate $j \in \{25, 26\}$ has $b_j = 0$ and is untouched by all of $C_{27}$. Any weight-1 Pauli on qubit $j$ lies in $C_{27}^\perp \setminus C_{27}$, so $d_{C^\perp} = 1 < 3$. $\square$

*(See `REPORT.md` §4.2 for the application to padded/extended lengths.)*

## Reproduction Commands (Workspace-Local Paths & Deterministic Seeds)

1. **Exact integer cutoff-sign certificate & signed equality witness replay (`4circ24_L1_c0` at $n=23$ and `[[25, 1, 9]]` at $n=25$):**
   ```bash
   python3 verify_certificates.py
   ```

2. **Verification suite (block-rotation closure for all $n \in \{21, 23, 25, 27\}$ + exact `Fraction`/Sturm rational root-counting certification with $A(1/3) > 0$ and strictly positive difference immediately below the pure endpoint $t=1$):**
   ```bash
   python3 gen_automorph.py sweep --seed 202604 > automorph_bases.txt
   python3 verify_repo.py
   ./stage3_f4_v3 --stdin < automorph_bases.txt
   ```

3. **Canonical shortened four-circulant `[24,12]_4 -> [23,11]_4` exhaustive sweep (shortenings of parents without weight-two words, canonical $M_3$-preserving signs & logical $T$-axis decoding) + deterministic SA (`n = 23`):**
   ```bash
   ./stage3_f4_v3 0 23 --seed 20260401 --steps 5000
   ```

4. **Sampled SA on `n = 25` starting from the exact `[[25, 1, 9]]` Bravyi–Kitaev code (`d_C=4`, logical distance `d_logical=9`, full dual minimum weight `4`, exact `q_*=3/7`):**
   ```bash
   ./stage3_f4_v3 0 25 --skip-4circ --seed-bk --seed 20260401 --steps 1500
   ```

5. **Sampled SA on `n = 27` (from `[[25, 1, 9]] + X_25 X_26` or `best23_seed.txt` padded):**
   ```bash
   ./stage3_f4_v3 0 27 --skip-4circ --seed-bk --seed 20260401 --steps 500
   ./stage3_f4_v3 0 27 --skip-4circ --seed-from-23 --seed 20260401 --steps 500
   ```

## Files

- `certificates/cutoff_sign_certificate.json`, `verify_certificates.py`, & `family_cutoff_tally.py` — Standalone deterministic integer cutoff-sign certificate ($7^k D(1/7) = 0$, $3^k A(1/3) > 0$, $P'(1) < 0$, $P(999/1000) > 0$, exact Sturm root count $0$ on $(3/7, 1)$), explicit signed equality witness (`4circ24_L1_c0`, 22 stabilizer generators + canonical $M_3$-preserving sign vector + logical $T$-axis operators $\bar{X}, \bar{Z}, \bar{Y} = i\bar{X}\bar{Z}$, full $2^{22}$ signed stabilizer group & 4 logical cosets replay), and reproducible family-wide integer cutoff tally (`355` canonical parents, `1,420` canonical representatives, `1,412` without weight-two words, `380` passing $A(1/3)>0, D(1/3)=0$, `4` attaining $3/7$, `0` with $q_* < 3/7$, with full $12 \times 12$ Hermitian Gram matrix checks before shortening and exact greatest-root enforcement).
- `REPORT.md` — Technical report of the canonical shortened four-circulant sweep, $n=27$ direct-extension parity lemma, canonical pure-input obstruction at $n=21, 27$, and sampled automorphism/SA searches.
- `stage3_f4_v3.c` — OpenMP C enumerator and L1-guided SA solver with **numerical** `long double` Sturm greatest-root estimates in $(0, 1)$, positive pure-input acceptance filter $A(1/3) > 0$, canonical GF(2) span tracking, and deterministic `--seed`/`--steps` support.
- `gen_automorph.py` — Deterministic $\mathbb{F}_4[x]/(x^{b_i}-1)$ primary-component candidate generator covering $n \in \{21, 23, 25, 27\}$.
- `automorph_bases.txt` — Replayable automorphism bases (`--seed 202604`, 773 bases across $n \in \{21, 23, 25, 27\}$).
- `verify_repo.py` — Independent Python verification of block-rotation closure (GF(2) symplectic row-space membership) and exact `Fraction`/Sturm rational root-counting threshold certification (including strictly positive difference immediately below $t=1$).
- `best23_seed.txt` — Captured `[23, 11]_4` four-circulant seed (`4circ24_L1_c0`, exact $q_* = 3/7$).
- `submission/code.json` — Certified `[[25, 1, 9]]` Bravyi–Kitaev code (logical distance $9$, full dual minimum weight $4$; `check_output.txt` included).
- `logs/` — **Historical diagnostic** 180s SA run logs (`v3*.log`, totaling 120,249 archived aggregate objective evaluations from earlier pre-`a3_gt0` numerical sweeps; retained per-thread summary logs support only aggregate evaluation counts and best numerical scores, with no per-proposal trajectories) and verified automorphism batch log (`v3_automorph_verified.log`).

## References & Sources

- **OpenRSI-Foundation PC-293 task & verifier:** `PC-000293/task.md` and `commons_founding.json` (<https://openrsi.foundation/openrsi-physics/#commons/p/PC-293>); submission instructions `join.txt` (<https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt>).
- **GF(4) stabilizer codes:** A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum error correction via codes over GF(4)*, IEEE Trans. Inform. Theory 44(4), 1369–1387 (1998), <https://arxiv.org/abs/quant-ph/9608006>.
- **Quantum erasure channel codes:** M. Grassl, T. Beth, and T. Pellizzari, *Codes for the quantum erasure channel*, Phys. Rev. A 56, 33–38 (1997), <https://arxiv.org/abs/quant-ph/9610042>.
- **Five-qubit threshold & concatenated `[[25, 1, 9]]` code:** S. Bravyi and A. Kitaev, *Universal quantum computation with ideal Clifford gates and noisy ancillas*, Phys. Rev. A 71, 022316 (2005), <https://arxiv.org/abs/quant-ph/0403025> (§V after Eq. (23) and Fig. 2).
- **Four-circulant Hermitian self-dual codes over $\mathbb{F}_4$:** M. Harada, *A method for constructing quaternary Hermitian self-dual codes and an application to quantum codes*, Des. Codes Cryptogr. 92, 2927–2948 (2024), <https://arxiv.org/abs/2401.15265>.
- **Magic-state distillation problem & signed weight enumerators:**
  - B. W. Reichardt, *Quantum universality from magic states distillation applied to CSS codes*, Quantum Inf. Process. 4, 251–264 (2005), <https://arxiv.org/abs/quant-ph/0411036>.
  - P. Rall, *Signed quantum weight enumerators characterize qubit magic state distillation*, <https://arxiv.org/abs/1702.06990> (2017).
  - A. R. Kalra and S. Prakash, *Invariant Theory, Magic State Distillation, and Bounds on Classical Codes*, <https://arxiv.org/abs/2501.10163> (2025/2026), Section 3.1 and Eq. (3.4) (T-type magic-state distillation threshold criterion / pure-input acceptance condition and canonical length restriction).
  - M. Zurel, S. Jana, and N. de Silva, *High-threshold magic state distillation with quantum quadratic residue codes*, Quantum Sci. Technol. 11, 045052 (2026), <https://arxiv.org/abs/2603.18560>.
  - Open Quantum Problems, Problem A40: <https://openquantumproblems.com/p/A40>.
