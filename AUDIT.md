# Audit of the original manuscript

**Original:** *Evaluations of harmonic multisums arising from thirteen hypergeometric transformations*, by Sumit Kumar Jha, 15 pages (`original/li_chu_harmonic_multisums_manuscript_v4.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 13 pages).
**Checks:** `verification/`. There are 182 automated checks and all pass; run `python3 verification/run_all.py`, which takes about 4 seconds.

## Summary

**No mathematical error was found.** Every displayed value was recomputed independently in double precision.

* **The nine harmonic sums** (Theorem 2.1) are summed directly from their definitions. The first 3000 terms are added exactly. The tail uses the exact asymptotic expansion of the summand, built from the Bernoulli-polynomial expansion of ψ, and is summed by Euler–Maclaurin. All nine agree with the closed forms to about 10⁻¹⁶.
* **The thirteen accelerated series** T₁₉–T₃₁ (Theorem 5.1) are summed directly from Appendix A and agree with the closed forms to about 10⁻¹⁴.
* **Intermediate claims:** every intermediate identity in Sections 3–6 was also checked separately (Section A below). This includes the branch-cut continuation in Lemma 4.2, which was checked against the stuffle relation and directly summed depth-two values.

## A. Independent confirmations

| Item | Method |
|---|---|
| Constants L, D, P | L from trigamma values; P cross-checked by the inversion formula for Li₃ |
| Weights (20); C_k = 2B_k − A_k | Exact rational arithmetic, k ≤ 11 |
| Lemma 3.1, (15)–(16) | Against the double series at test points |
| (17); digamma and trigamma values | Direct summation and an independent ψ, ψ₁ |
| Table 1; Σ c = 0; K-table | Exact partial fractions; exact Fourier sums |
| (21)–(23) | Discrete Fourier coefficients of the residue vectors |
| (27)–(28) | Against numerical derivatives of the series |
| Lemma 3.3: M_A, M_C, N_A | A(z) and C(z) obtained by tanh–sinh integration of (27)–(28) along the segments; also (29)–(35) and the inversion identity |
| Bloch–Wigner facts | D(ξ), D(ω), D(z₀), D(b), the five-term relation, the argument lists, and the arguments of 1 − b and 1 − z₀ |
| Lemma 3.2 (18) | For each of S₃–S₉, the Fourier term computed from the quadrature values plus e_j reproduces the directly computed S_j |
| e₃–e₉ | Formula (19) = the listed Q-combinations = the closed forms (40)–(43) |
| (37)–(39) | With the closed-form M's |
| Lemma 4.1 (44) | Exact partial fractions; series summed directly; L(3,χ₋₃) checked |
| Lemma 4.2 (45), (46), (47), (53), (54), Im Li₂,₁(ω,ω) | Li₂,₁(ω, ω^t) summed directly (residue classes mod 3); (46) and (47) also checked for real z |
| (49), (50), (51), (52) | V(z) = G(z) for real z; G′; the jump of Li₃; G(ω) checked against the stuffle relation (48); only 1 − z² crosses its cut on the path |
| Special values before (52) | Direct evaluation |
| (55) and the assembly of S₁ | From the directly summed Li₂,₁ values |
| Theorem 5.1 (58)–(70) | Direct summation of Appendix A (80 terms) |
| (71), (72) | Consistent with the directly computed T_j and S_j. R₂₃ and R₃₁ were also summed from their definitions in Li–Chu |
| (73) | Direct |
| Proposition 6.1 | Exact partial fractions; R₂₉ summed directly; the Li–Chu form agrees |

**Check against the source paper:** I compared the manuscript with Li and Chu, *Electron. Res. Arch.* 34 (2026). Their identities (19), (20), (23), (29) and (31) match the manuscript's transcription, and their §7.5 indeed leaves the nine sums open.

## B. Presentation issues fixed in the rewrite

| # | Issue | Resolution |
|---|---|---|
| B1 | **Symbol clashes:** ζ meant both the Riemann zeta function and the root of unity ξ ("Set ζ = ξ"); D meant both Li₂(−1/3) and the Bloch–Wigner function; P meant both Im Li₃(W) and the weight P_k; W meant both 1 − ω and the Fourier generating function; C(x) and C_k clashed; K_{j,p} clashed with K_{a,b}(n); b meant both W/3 and the weight B_k. | Renamed: the constants are now sans-serif 𝖫, 𝖣, 𝖯; the weights are p_k, a_k, b_k, c_k; the Bloch–Wigner function is D_BW; the generating functions are 𝓕_w, 𝓐, 𝓑, 𝓒; the root ξ is used throughout; the Fourier constants are κ_{j,p}; the series weights are φ_{a,b} and θ_{a,b}; the partial-fraction coefficients are γ_a; u₀ = W/3; the depth-two function is 𝒢 |
| B2 | Notation was scattered over §1–§3. | One "Notation" subsection, and Theorem 1.1 stated in the introduction. |
| B3 | References [1] (Bailey) and [4] (Chu–Zhang) were listed but never cited. | Both are now cited in the introduction. Li–Chu's paper states that it builds on Chu–Zhang's transformation for well-poised series. |
| B4 | Lemma 3.2 had an awkward hypothesis ("for the shifts … that occur below"), and the proof did not say where the absolute convergence comes from. | Hypotheses stated precisely, and the proof's two cases (a > 0 and a < 0) written out. |
| B5 | "Boundary values … Abel limits" appeared before the functions were introduced. | The boundary values are now defined at the point where they are used, as continuation along segments, equivalently radial limits. |
| B6 | In Lemma 4.1 the step "after shifting the first part of S₂" was unexplained. | Added p_{k+1} − p_k = 3/(3k+1) + 3/(3k+2), and the value of Σ(3k+2)⁻³ in terms of ζ(3) and L(3,χ₋₃). |
| B7 | In the proof of N_A, the conjugate relations used were not stated. | Stated: Im Li₂(−z₀) = −Im Li₂(z₀) and Im Li₂(W̄/3) = −Im Li₂(u₀). |
| B8 | The notation (1)³_n could be misread as (1)_{3n}, which would give a divergent series. | Rewritten as (1)_n³ = (n!)³. |
| B9 | Data availability said "Not applicable", and there was no author address or contributions statement. | Full address, contributions statement, and a link to the scripts. The original funding, conflict-of-interest and AI-use statements are kept. |

## C. Observations

1. **Reliance on Li and Chu.** The values of R₂₄–R₂₈ and R₃₀ are quoted from Li–Chu. Here they were checked only through consistency with (71), using the independently computed T_j and S_j. Since the T_j are also summed directly, the final Theorem 5.1 does not depend on these quoted values.
2. **The p = 0 Fourier mode and convergence.** The argument for interchanging the limits in Lemma 3.2 (Abel summation) is standard but brief. The numerical confirmation of (18) for every S_j supports it.
