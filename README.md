# Evaluations of harmonic multisums arising from thirteen hypergeometric transformations

**Sumit Kumar Jha**, Greater Noida, Uttar Pradesh, India (sumitkumarjha75@gmail.com)

Li and Chu (*Electron. Res. Arch.* 34 (2026)) proved thirteen transformations, (19)–(31) in their paper. Each turns a slowly convergent harmonic sum into a rapidly convergent hypergeometric series. They left the nine harmonic sums involved unevaluated. This repository evaluates all nine, and hence all thirteen series. It contains the manuscript, an audit of the earlier version, and verification scripts.

## Results

* **Theorem 1.1.** All nine sums S₁, …, S₉ have closed forms.
  * Seven of them (S₃, …, S₉) involve only Li₂(−1/3), L(2, χ₋₃), log 2, log 3 and π.
  * The other two (S₁, S₂) also involve ζ(3) and Im Li₃(1 − e^{2πi/3}).
* **Theorem 4.1.** Closed forms for the thirteen accelerated series T₁₉, …, T₃₁.
* **Proposition 5.1.** A simpler, equivalent form of one rational series from Li–Chu.

**Method:** each weight is split by residue classes modulo 3 or 6. The resulting sums are evaluated as finite Fourier sums at sixth or cube roots of unity (colored Euler sums), with explicit boundary corrections. The trilogarithmic case requires a carefully tracked analytic continuation.

## Layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | Rewritten manuscript (13 pages) |
| `AUDIT.md` | Audit: confirmations, presentation fixes, observations |
| `original/` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |

## Running the checks

```bash
python3 verification/run_all.py
```

This runs 182 checks in about 4 seconds.

| Script | What it checks |
|---|---|
| `check_A_nine_sums.py` | Direct high-accuracy summation of S₁–S₉ (exact head, plus an asymptotic Euler–Maclaurin tail) against Theorem 1.1; the constants; the weights; Lemma 4.1 |
| `check_B_dilog_section.py` | Section 2 (S₃–S₉): F(x,y), Q(r,s), ψ and ψ₁ values, the partial fractions, the Fourier constants, the boundary corrections e_j, M_A, M_C and N_A from numerical integration, Bloch–Wigner facts, and the decomposition formula for each S_j |
| `check_C_trilog_section.py` | Section 3 (S₁, S₂): Li₂,₁ at cube roots of unity summed directly, the cubic identity, U, the inversion formula, V(z), the branch correction and the stuffle relation |
| `check_D_accelerated.py` | T₁₉–T₃₁ summed directly from their definitions; Li–Chu's substitution formulas; the two relations between series; Proposition 5.1 |

`verification/nlib.py` holds the shared numerics: polylogarithms on the principal branch, ψ and ψ₁, and the asymptotic summation of slowly convergent harmonic series.

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
