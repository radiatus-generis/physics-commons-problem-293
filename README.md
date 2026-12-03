# PC-293 Submission Package

Clean reproduction package for the $n \le 27$ $\mathbb{F}_4$-linear stabilizer code search (`stage3_f4_v3.c`), `gen_automorph.py`, captured $q_* = 3/7$ seed (`best23_seed.txt`), and run logs.

## Build

```bash
gcc -O3 -march=native -fopenmp -Wall -Wextra stage3_f4_v3.c -o stage3_f4_v3 -lm
```

## Reproduction Commands

1. **Uncapped four-circulant `[24,12]_4 -> [23,11]_4` sweep + 180s SA (`n = 23`):**
   ```bash
   ./stage3_f4_v3 180 23 > v3_sa23_37.log 2>&1
   ```

2. **180s SA on `n = 25` starting from the exact `[[25, 1, 9]]` Bravyi–Kitaev code (`d_C=4, d_Cp=9, q_*=3/7`):**
   ```bash
   ./stage3_f4_v3 180 25 --skip-4circ --seed-bk > v3_sa25_bk.log 2>&1
   ```

3. **180s SA on `n = 27` (`[[25, 1, 9]] + X_25 X_26` or `best23_seed.txt` padded):**
   ```bash
   ./stage3_f4_v3 180 27 --skip-4circ --seed-bk > v3_sa27_bk.log 2>&1
   ./stage3_f4_v3 180 27 --skip-4circ --seed-from-23 > v3_sa27_seed23.log 2>&1
   ```

4. **Automorphism-invariant `gen_automorph.py` sweep (`n = 21, 23, 25, 27`) via `--stdin`:**
   ```bash
   python3 gen_automorph.py sweep | ./stage3_f4_v3 --stdin
   ```

## Files

- `REPORT.md` — Technical report of the formulation, exhaustive sweep, frontier tests, and $n = 27$ parity obstruction proof.
- `stage3_f4_v3.c` — OpenMP C enumerator and L1-guided SA solver (`n = 21, 23, 25, 27`).
- `gen_automorph.py` — $\mathbb{F}_4[x]/(x^{b_i}-1)$ automorphism-invariant code generator.
- `best23_seed.txt` — Captured `[23, 11]_4` four-circulant seed at $q_* = 0.428571428571$ ($3/7$).
- `logs/` — Full run logs (`v3*.log`).
