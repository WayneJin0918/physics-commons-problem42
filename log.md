# Research & Optimization Log — Problem 42 (`gluon-amplitude-slp`)

All final derivations, algebraic simplifications, and SLP generators in this repository are derived strictly from pre-`2026-11-03` primary physics literature (Parke–Taylor 1986, KLT 1986, Berends–Giele 1987/1988, Mangano–Parke–Xu 1988, Kleiss–Kuijf 1989, Mangano–Parke 1991, Del Duca–Dixon–Maltoni 2000, BCFW 2005, BCJ 2008). Full redacted transcripts of the main coordinator session and all four delegated subagent sessions are archived in `trace/`.

---

## 1. Calibration Track Progression (`submission/n5.slp`)

| Milestone | Ops | Key Algebraic Change | Trace |
|---|---:|---|---|
| Built-in benchmark record $R$ | 113 | Reference target | — |
| Matching-coordinate formulation (v1) | 86 | Rewrote $S_5$ in $K_4$ perfect-matching variables $(x, y, z, u, v, w, A, B, C)$ with single final division | `trace/subagent_n5_a187bd0f.jsonl` |
| Shared $m_1$ and $\tilde{W}_{1/2}$ collapse (v2) | 85 | Unified $P_{4,4} = \tilde{W}_{1/2}^2 - (uv)^2$ with the 12-cycle numerator factor $m_1 = xy - \tilde{D}$ | `trace/subagent_n5_a187bd0f.jsonl` |
| Exact quartic identity $-R/2 = \tilde{W}_{1/2} - w^2$ (v3–v4) | 84 | Eliminated $u^2, v^2$ from $N_4 = 4(-H/2)^2 - 3\Delta$ via $\tilde{W}_{1/2} - w^2 = -(u^2+v^2+w^2)/2$ | `trace/subagent_n5_a187bd0f.jsonl` |
| Factoring $\frac{1}{2} S_1$ into `num_cyc` and `N4` (v5, **final**) | **83** | Shared $\frac{1}{2} S_1$ across $-H/2$, `term0`, and $2C + S_1 = 2(C + \frac{1}{2}S_1)$; formal degree bound `20` | `trace/subagent_n5_a187bd0f.jsonl` |

### Verified Tightness Checks (`n5.slp`)
- Exhaustive search over polynomial factoring schedules and C++ superoptimizer passes over the 5-dot-product rational basis confirmed no further 1- or 2-op algebraic savings within the 35-op Lorentz dot-product front-end.

---

## 2. Main Track Progression (`submission/n6.slp`)

| Milestone | Ops | Key Architectural & Algebraic Changes | Trace |
|---|---:|---|---|
| Built-in benchmark record $R$ | 4,323 | Reference target | — |
| Initial analytic Möbius + Veronese-5 + KLT rank-4 + BCJ + $C_6$ pipeline (v1) | 2,670 | Combined $SL(2,\mathbb{C})$ Möbius spinor gauge, analytic $\text{MHV}_6$, helicity-summed $5\times 5$ Veronese tensor $S_{\text{mat}}$, 4D KLT rank-4 reduction ($4 \to 6$), 3-step BCJ expansion ($6 \to 24$), and $V_4$ WHT $C_6$ contraction | `trace/trajectory.jsonl` |
| Stage 1–2 Möbius & $\text{MHV}_6$ tightening (v2–v3) | 2,561 | $W_0 = 1$ gauge, leg-4 elimination, shared $c_{s,j}$, zero-inversion bipartite Hamiltonian-path 60-cycle sum | `trace/trajectory.jsonl` |
| Architectural restructuring of Stages 3a–3f (v4–v11) | 2,388 | Exploited lower-triangular zeros of $L_4$ in BCJ, eliminated explicit $UDU^T(S_{\text{mat}})$ via direct $M = U_F S U_F^T$ and div-$LDL^T(M)$, absorbed row denominators into $L_F$, and tightened Stage 3a/3b identities | `trace/subagent_n6_arch_2defd5e2.jsonl` |
| Parallel deep optimization of Stages 1, 2b, 3e, 3f (`-70` ops) | 2,318 | Direct-div scaled $q_i/\tilde{\zeta}_i$ in Stage 1a; $s_{15}^4 = s_{01}^4 s_{05}^4$ in Stage 2a; 57-op BCJ setup in Stage 3e; **8-bucket indefinite-$M_0$ + weight-6-shared $M_1$ $V_4$ WHT** in Stage 3f (`526 + 71 = 597` ops) | `trace/subagent_n6_12ef_aecb9ae0.jsonl` |
| Parallel deep optimization of Stages 3a, 3b, 3c, 3d (`-164` ops) | 2,224 | Exact triplet identity $\text{TC}_{13} = \frac{1}{2}(\sum \tilde{N}_g) h_2$, norm identity $3\sum \tilde{N}_g^2 = (\sum \tilde{N}_g)^2 + 2 r_s^2 |h_2|^2$, $\sum D_{g,d} = -s_{234}^2$, affine $v_I = (W_1+1)v_{III} - s_{234}\langle bc\rangle$, double zero-sum reduction; KLT–$v_{II}$ linear identities; $W_{\text{row}}$ separation & $(1, t_i)$ factoring in 3b | `trace/subagent_n6_3abcd_7e58a869.jsonl` |
| Merged pipeline + cross-stage CSE (v13, initial submission) | 2,150 | Pulled global $\lambda_{f1}^2$ out of `3d` into `3f2` (`-3` ops), shared `s04 + W5` between Stage 3c and `s_triple(0,4,5)` (`-1` op). *Note: v13 retained an earlier rank-1 determinant-square Stage 2c (`2c_Dred2_final`, 20 ops) which was flagged during review as adopting a post-2026-11-03 identity and subsequently replaced in v14.* | `trace/trajectory.jsonl` |
| **Pre-2026-11-03 Stage 2c replacement (v14, final)** | **2,227** | Completely removed `2c_Dred2_final` (20 ops) and derived a direct **3-matching DDM 5-neighbor $1/N_c^2$ subleading MHV contraction** (`2c_ddm_sub_final`, 101 ops) strictly from Parke–Taylor (1986), Mangano–Parke (1991, Appendix D, `hep-th/0509223`), and Del Duca–Dixon–Maltoni (2000, `hep-ph/9910563`). Automatic CSE shared 4 ops with `3a2_p_dab_v` (`79 -> 75`), yielding **2,227 ops** (`score: 69.2883`, formal degree bound `7,482,078,700,845`). | `trace/trajectory.jsonl` |

---

## 3. Investigated Alternatives & Verified Dead Ends

1. **Alternative Stage 2c pre-2026-11-03 contractions tested during v14 revision**:
   - Direct 24-ordering Parke–Taylor vector + $V_4$ WHT of $B_{\text{sub}}$: `387` ops.
   - Reciprocal 3-matching DDM row sum ($r_{ij} = 1/\langle ij \rangle$): `229` ops.
   - Zero-division polynomial 3-matching DDM sum in $z_2, z_3, z_4$: `200` ops $\to$ `175` ops (factored $A_k, B_k$ + $C_k$ regrouping) $\to$ **`101` ops** (final closed-form $tC_k$ in $(x_k, y_k)$ coordinates sharing Stage `2b_lead60` squared norms).
   - Mangano–Parke (1991, Appendix D) 15-octahedron ($K_6 \setminus M$) grouping: 138-term expanded polynomial per octahedron; proved exact equivalence to the 24-ordering DDM $B_{\text{sub}}$ matrix (`exact diff = 0`) and used the compact 3-matching DDM contraction instead.
2. **Alternative Veronese 3+3 partitions (all 10 subsets of $\{0,\dots,5\}$)**: Partition $\{2, 3, 4\} \mid \{0, 1, 5\}$ minimizes coupling between the Möbius gauge frame $\{0, 1, 5\}$ and NMHV channels.
3. **All $\binom{6}{4} = 15$ BCJ basis subsets, $4! = 24$ row permutations of $F_{b4}$, $5! = 120$ column permutations, and 16 hybrid `{unit_L, unit_U}` LU pivot patterns**: Confirmed minimal fill-in of the chosen basis and pivot schedule.
4. **Reduced row echelon form (RREF) of $F_{b4}$**: Higher op count than direct-div LU($F_{b4}$) with row-denominator absorption into $L_F$.
5. **Direct evaluation of $B^T C_6 B$ on the 6-dimensional BCJ basis**: Produces rational entries of degree $\ge 16$ in Mandelstam invariants, far more expensive than the sparse 3-step BCJ expansion on the 4 triangular columns of $L_4$.
6. **Pre-multiplying $P = B K$**: Costs $+129$ ops relative to factored 3-step BCJ.
7. **$S_3$-first + $\mathbb{Z}_2$-reversal decomposition of $C_6$**: Lower bounded at $\ge 616$ ops across 4 vectors, versus 526 ops (bucket evaluation) for the 8-bucket $V_4 \triangleleft S_4$ WHT.
8. **Lazy scale propagation catch**: `SLP2.add(x, x)` creates a lazy scale-2 wrapper causing repeated downstream scale materialization (`+22` ops); explicitly normalizing shared scaled nodes (`norm_val`) eliminated all redundant scale emissions.

---

## 4. Verification Summary

- **Independent exact rational ($\mathbb{Q}[i]$) verification (`src/verify_exact.py`)**: Exact `Fraction` zero-error agreement (`diff == 0`) with first-principles Berends–Giele recursion on exact rational Householder kinematics at $n = 4$ (analytic $S_4$, Parke–Taylor, Ward identity), $n = 5$ (2 points), and $n = 6$ (1 point); exact $\mathbb{Q}[i]$ equivalence of Mangano–Parke (1991, Appendix D), $SU(3)$ DDM colour sum, and the 3-matching DDM subleading $\text{MHV}_6$ formula; exact 300-vector proof of the 8-bucket $C_6$ identity; and 3 independent 160-bit $\mathbb{F}_p[i]$ random-prime rounds.
- **Official `check.py` verification (`check_output.txt`)**: Passed 3 independent dual-track rounds (`valid: true, level: A, milestone: L3, score: 69.2883, cost_n6: 2227, cost_n5: 83`) plus both single-track checks (`n6`-only: `50.7806`; `n5`-only: `18.5076`).
