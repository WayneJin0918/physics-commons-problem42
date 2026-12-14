# Research & Optimization Log — Problem 42 (`gluon-amplitude-slp`)

All derivations, algebraic simplifications, and code implementations were developed from first principles using the primary physics literature (Parke–Taylor, KLT, Berends–Giele, Kleiss–Kuijf, DDM, BCFW, BCJ) without consulting any external operation-count-optimised amplitude programs or benchmark solution archives.

---

## 1. Calibration Track Progression (`submission/n5.slp`)

| Milestone | Ops | Key Algebraic Change |
|---|---:|---|
| Built-in benchmark record $R$ | 113 | Reference target |
| Matching-coordinate formulation (v1) | 86 | Rewrote $S_5$ in $K_4$ perfect-matching variables $(x, y, z, u, v, w, A, B, C)$ with single final division |
| Shared $m_1$ and $\tilde{W}_{1/2}$ collapse (v2) | 85 | Unified $P_{4,4} = \tilde{W}_{1/2}^2 - (uv)^2$ with the 12-cycle numerator factor $m_1 = xy - \tilde{D}$ |
| Exact quartic identity $-R/2 = \tilde{W}_{1/2} - w^2$ (v3–v4) | 84 | Eliminated $u^2, v^2$ from $N_4 = 4(-H/2)^2 - 3\Delta$ via the exact identity $\tilde{W}_{1/2} - w^2 = -(u^2+v^2+w^2)/2$ |
| Factoring $\frac{1}{2} S_1$ into `num_cyc` and `N4` (v5, **final**) | **83** | Shared $\frac{1}{2} S_1$ across $-H/2$, `term0`, and $2C + S_1 = 2(C + \frac{1}{2}S_1)$; formal degree bound `20` |

### Verified Tightness Checks (`n5.slp`)
- Exhaustive search over polynomial factoring schedules and C++ superoptimizer passes over the 5-dot-product rational basis confirmed no further 1- or 2-op algebraic savings within the 35-op Lorentz dot-product front-end.

---

## 2. Main Track Progression (`submission/n6.slp`)

| Milestone | Ops | Key Architectural & Algebraic Breakthroughs |
|---|---:|---|
| Built-in benchmark record $R$ | 4,323 | Reference target |
| Initial analytic Möbius + Veronese-5 + KLT rank-4 + BCJ + $C_6$ pipeline (v1) | 2,670 | Combined $SL(2,\mathbb{C})$ Möbius spinor gauge, analytic $\text{MHV}_6$, helicity-summed $5\times 5$ Veronese tensor $S_{\text{mat}}$, 4D KLT rank-4 reduction ($4 \to 6$), 3-step BCJ expansion ($6 \to 24$), and $V_4$ WHT $C_6$ contraction |
| Stage 1–2 Möbius & $\text{MHV}_6$ tightening (v2–v3) | 2,561 | $W_0 = 1$ gauge, leg-4 elimination, shared $c_{s,j}$, zero-inversion bipartite Hamiltonian-path 60-cycle sum |
| Stage 3e sparse-column BCJ + Stage 3f $V_4$ WHT refinements (v4–v6) | 2,497 | Exploited lower-triangular zeros of $L_4$ in BCJ steps; shared $V_4$ WHT linear combinations |
| Stage 3d LU($F$) + direct $M = U_F S U_F^T$ + div-$LDL^T$ (v7–v9) | 2,413 | Eliminated explicit $UDU^T(S_{\text{mat}})$ factorization; absorbed row denominators directly into $L_F$ |
| Stage 3a triplet / norm / row-sum identities & 3b channel separation (v10–v11) | 2,388 | Early algebraic identities across Stages 3a and 3b |
| Parallel deep optimization of Stages 1, 2, 3e, 3f (`-70` ops) | 2,318 | Direct-div scaled $q_i/\tilde{\zeta}_i$ in Stage 1a; $s_{15}^4 = s_{01}^4 s_{05}^4$ & symmetric $D_{\text{red},2}$ in Stage 2; 57-op BCJ setup in Stage 3e; **8-bucket indefinite-$M_0$ + weight-6-shared $M_1$ $V_4$ WHT** in Stage 3f (`526 + 71 = 597` ops) |
| Parallel deep optimization of Stages 3a, 3b, 3c, 3d (`-164` ops) | 2,224 | Exact triplet identity $\text{TC}_{13} = \frac{1}{2}(\sum \tilde{N}_g) h_2$, norm identity $3\sum \tilde{N}_g^2 = (\sum \tilde{N}_g)^2 + 2 r_s^2 |h_2|^2$, $\sum D_{g,d} = -s_{234}^2$, affine $v_I = (W_1+1)v_{III} - s_{234}\langle bc\rangle$, double zero-sum reduction; KLT–$v_{II}$ linear identities; $W_{\text{row}}$ separation & $(1, t_i)$ factoring in 3b |
| Merged pipeline + cross-stage CSE (`-4` ops, **v13 final**) | **2,150** | Merged both optimized halves, pulled global $\lambda_{f1}^2$ out of `3d` into `3f2` (`-3` ops), shared `s04 + W5` between Stage 3c and `s_triple(0,4,5)` (`-1` op); global collision audit confirmed 0 algebraic `±` collisions |

---

## 3. Investigated Alternatives & Verified Dead Ends

The following architectural variants were implemented or analyzed algebraically and rejected after showing higher operation counts or degree blowup:

1. **Alternative Veronese 3+3 partitions (all 10 subsets of $\{0,\dots,5\}$)**: Partition $\{2, 3, 4\} \mid \{0, 1, 5\}$ minimizes coupling between the Möbius gauge frame $\{0, 1, 5\}$ and the NMHV channels.
2. **All $\binom{6}{4} = 15$ BCJ basis subsets and $4! = 24$ row permutations of $F_{b4}$, plus all $5! = 120$ column permutations and 16 hybrid `{unit_L, unit_U}` LU pivot patterns**: Confirmed the selected ordering and pivot structure achieve minimal fill-in.
3. **Reduced row echelon form (RREF) of $F_{b4}$**: Increased op count compared to direct-div LU($F_{b4}$) with row-denominator absorption into $L_F$.
4. **Direct evaluation of $B^T C_6 B$ on the 6-dimensional BCJ basis**: Produces rational entries of degree $\ge 16$ in Mandelstam invariants, far more expensive than applying the sparse 3-step BCJ expansion on the 4 triangular columns of $L_4$.
5. **Pre-multiplying $P = B K$ (combining BCJ and KLT into a single $24 \times 4$ matrix)**: Costs $+129$ ops relative to factored 3-step BCJ.
6. **$S_3$-first + $\mathbb{Z}_2$-reversal decomposition of $C_6$**: Lower bounded at $\ge 616$ ops across 4 vectors, versus 526 ops (bucket evaluation) for the 8-bucket $V_4 \triangleleft S_4$ WHT.
7. **Direct `la_i`/`lt_i` spinor input route in Stage 1a vs. $p_i^\mu$-based Möbius ratios**: Higher operation count due to complex spinor multiplications vs. real momentum ratios.
8. **Lazy scale propagation bug caught during merging**: `SLP2.add(x, x)` returned a lazy scale-2 wrapper causing repeated downstream scale materialization (`+22` ops); normalizing `two_r_s`, `lam_f1`, `two_W1`, `two_W5` recovered the full optimal count.

---

## 4. Verification Summary

- **Independent exact rational ($\mathbb{Q}[i]$) verification (`src/verify_exact.py`)**: Exact `Fraction` zero-error agreement (`diff == 0`) with first-principles Berends–Giele recursion on exact rational Householder kinematics at $n = 4$ (analytic $S_4$, Parke–Taylor, Ward identity), $n = 5$ (2 points), and $n = 6$ (1 point), plus exact 300-vector proof of the 8-bucket $C_6$ identity and 3 independent 160-bit $\mathbb{F}_p[i]$ random-prime rounds.
- **Official `check.py` verification (`check_output.txt`)**: Passed 3 independent dual-track rounds (`valid: true, level: A, milestone: L3, score: 70.709, cost_n6: 2150, cost_n5: 83`) plus both single-track checks (`n6`-only: `52.2013`; `n5`-only: `18.5076`).
