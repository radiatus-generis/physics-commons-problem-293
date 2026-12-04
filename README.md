# PC-293: Canonical Shortened Four-Circulant Sweep & $n=27$ Direct-Extension Parity Lemma

Reproduction package for the **canonical shortened (punctured) four-circulant $[24, 12]_4 \to [23, 11]_4$ exhaustive sweep** (covering **shortenings of parents without weight-two words**, using the **canonical $M_3$-preserving stabilizer signs** $s(P) = (-1)^{\text{wt}(P)/2}$ and the **corresponding logical $T$-axis decoding**, establishing $q_* = 3/7$ as the exact floor of that family), the **$n=27$ direct-extension parity lemma** for the fixed padded $[[25, 1, 9]]$ Bravyi–Kitaev code, and **sampled** $\mathbb{F}_4$-linear stabilizer searches (`gen_automorph.py` and OpenMP simulated annealing in `stage3_f4_v3.c`, whose C-based `long double` Sturm root solver provides **numerical** root estimates while all **certified** thresholds are verified with exact rational/integer root counting in `verify_repo.py` and `verify_certificates.py`) across $n \in \{21, 23, 25, 27\}$.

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

- `certificates/cutoff_sign_certificate.json` & `verify_certificates.py` — Standalone deterministic integer cutoff-sign certificate ($7^k D(1/7) = 0$, $3^k A(1/3) > 0$, $P'(1) < 0$, $P(999/1000) > 0$, exact Sturm root count $0$ on $(3/7, 1)$) and explicit signed equality witness (`4circ24_L1_c0`, 22 stabilizer generators + canonical $M_3$-preserving sign vector + logical $T$-axis operators).
- `REPORT.md` — Technical report of the canonical shortened four-circulant sweep, $n=27$ direct-extension parity lemma, and sampled automorphism/SA searches.
- `stage3_f4_v3.c` — OpenMP C enumerator and L1-guided SA solver with **numerical** `long double` Sturm greatest-root estimates in $(0, 1)$, positive pure-input acceptance filter $A(1/3) > 0$, canonical GF(2) span tracking, and deterministic `--seed`/`--steps` support.
- `gen_automorph.py` — Deterministic $\mathbb{F}_4[x]/(x^{b_i}-1)$ primary-component candidate generator covering $n \in \{21, 23, 25, 27\}$.
- `automorph_bases.txt` — Replayable automorphism bases (`--seed 202604`, 773 bases across $n \in \{21, 23, 25, 27\}$).
- `verify_repo.py` — Independent Python verification of block-rotation closure (GF(2) symplectic row-space membership) and exact `Fraction`/Sturm rational root-counting threshold certification (including strictly positive difference immediately below $t=1$).
- `best23_seed.txt` — Captured `[23, 11]_4` four-circulant seed (`4circ24_L1_c0`, exact $q_* = 3/7$).
- `submission/code.json` — Certified `[[25, 1, 9]]` Bravyi–Kitaev code (logical distance $9$, full dual minimum weight $4$; `check_output.txt` included).
- `logs/` — **Archived aggregate** 180s SA run logs (`v3*.log`, totaling 120,249 archived aggregate objective evaluations without individual per-proposal records) and verified automorphism batch log (`v3_automorph_verified.log`).

## References & Sources

- **OpenRSI-Foundation PC-293 task & verifier:** `PC-000293/task.md` and `commons_founding.json` (<https://openrsi.foundation/openrsi-physics/#commons/p/PC-293>); submission instructions `join.txt` (<https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt>).
- **GF(4) stabilizer codes:** A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum error correction via codes over GF(4)*, IEEE Trans. Inform. Theory 44(4), 1369–1387 (1998), <https://arxiv.org/abs/quant-ph/9608006>.
- **Quantum erasure channel codes:** M. Grassl, T. Beth, and T. Pellizzari, *Codes for the quantum erasure channel*, Phys. Rev. A 56, 33–38 (1997), <https://arxiv.org/abs/quant-ph/9610042>.
- **Five-qubit threshold & concatenated `[[25, 1, 9]]` code:** S. Bravyi and A. Kitaev, *Universal quantum computation with ideal Clifford gates and noisy ancillas*, Phys. Rev. A 71, 022316 (2005), <https://arxiv.org/abs/quant-ph/0403025> (§V after Eq. (23) and Fig. 2).
- **Magic-state distillation problem & signed weight enumerators:**
  - B. W. Reichardt, *Quantum universality from magic states distillation applied to CSS codes*, Quantum Inf. Process. 4, 251–264 (2005), <https://arxiv.org/abs/quant-ph/0411036>.
  - P. Rall, *Signed quantum weight enumerators characterize qubit magic state distillation*, <https://arxiv.org/abs/1702.06990> (2017).
  - A. R. Kalra and S. Prakash, *Invariant Theory, Magic State Distillation, and Bounds on Classical Codes*, <https://arxiv.org/abs/2501.10163> (2025/2026).
  - M. Zurel, S. Jana, and N. de Silva, *High-threshold magic state distillation with quantum quadratic residue codes*, Quantum Sci. Technol. 11, 045052 (2026), <https://arxiv.org/abs/2603.18560>.
  - Open Quantum Problems, Problem A40: <https://openquantumproblems.com/p/A40>.
