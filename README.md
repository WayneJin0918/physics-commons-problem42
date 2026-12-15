# Exact Straight-Line Programs for Five- and Six-Gluon Tree-Level Squared Matrix Elements ($S_5$ and $S_6$) in $SU(3)$ QCD

**OpenPhysics-Bench Problem 42 (`gluon-amplitude-slp`) — Dual-Track Solution**

This repository provides self-contained, zero-approximation generators and independent exact rational ($\mathbb{Q}[i]$) + finite-field ($\mathbb{F}_p[i]$) verification scripts for the colour- and helicity-summed tree-level squared matrix elements of pure-gluon scattering in $SU(3)$ QCD ($g_s = 1$, $\mathrm{Tr}(t^a t^b) = \frac{1}{2}\delta^{ab}$, no initial-state averaging, no identical-particle symmetry factor), derived strictly from pre-`2026-11-03` primary physics literature:

- **Main Track (`submission/n6.slp`) — $gg \to gggg$ ($S_6$)**: **2,227 real arithmetic operations** (formal degree bound $7{,}482{,}078{,}700{,}845 < 2^{64}$, zero dead code).
- **Calibration Track (`submission/n5.slp`) — $gg \to ggg$ ($S_5$)**: **83 real arithmetic operations** (formal degree bound $20 < 2^{64}$, zero dead code).

---

## 1. Summary of Results & Official Checker Verdict

| Track | Baseline $B$ (AI Search) | Built-in Record $R$ | Strong Target $T$ | **This Solution** | Reduction vs. $R$ | Track Score $v$ | Formal Degree Bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`n6.slp` ($S_6$, 80%)** | 1,552,103 | 4,323 | 1,080 | **2,227** | **$-2{,}096$ ($-48.48\%$)** | **63.4758** | $7{,}482{,}078{,}700{,}845$ |
| **`n5.slp` ($S_5$, 20%)** | 86,036 | 113 | 80 | **83** | **$-30$ ($-26.55\%$)** | **92.5383** | $20$ |
| **Combined Weighted Score** | 0.0000 | 30.0000 | 100.0000 | **69.2883** | **Grade A / L3** | **69.2883** | `< 2^64` |

### Operation-Type Breakdown

| File | Total Ops | `add` | `sub` | `mul` | `div` | `neg` | Dead Ops |
|---|---:|---:|---:|---:|---:|---:|---:|
| `submission/n5.slp` | **83** | 18 | 19 | 45 | 1 | 0 | 0 |
| `submission/n6.slp` | **2,227** | 632 | 513 | 954 | 128 | 0 | 0 |

### Verbatim Official `check.py` Output

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 69.2883, "cost_n6": 2227, "cost_n5": 83, "track_scores": {"n6": 63.4758, "n5": 92.5383}, "records_version": "732569e3ac6c", "message": "n6.slp correct, 2227 operations (degree bound 7482078700845); n5.slp correct, 83 operations (degree bound 20) | track scores n6 63.4758, n5 92.5383 | 1.0s | using built-in records (records file not present)"}
```

Full multi-round dual-track and single-track checker outputs are archived verbatim in [`check_output.txt`](check_output.txt).

---

## 2. Mathematical Derivation of `n5.slp` (83 Operations)

For five gluons, every non-vanishing tree helicity configuration is MHV or $\overline{\text{MHV}}$ (Parke & Taylor, 1986). Using the Del Duca–Dixon–Maltoni (DDM) colour decomposition (Del Duca, Dixon & Maltoni, 2000) and the Kleiss–Kuijf (KK) relations (Kleiss & Kuijf, 1989), the $SU(3)$ colour- and helicity-summed squared matrix element collapses identically to the cyclic sum over the 12 unoriented 5-cycles of $K_5$:
$$S_5 = 2 (N_c^2 - 1) N_c^3 \left(\sum_{1 \le i < j \le 5} s_{ij}^4\right) \frac{1}{2} \sum_{\sigma \in S_4 / \mathbb{Z}_2} \frac{1}{s_{1\sigma_2} s_{\sigma_2 \sigma_3} s_{\sigma_3 \sigma_4} s_{\sigma_4 \sigma_5} s_{\sigma_5 1}}, \qquad (N_c = 3).$$

Working directly in the five independent Lorentz dot products $d_{ij} = p_i \cdot p_j = s_{ij}/2$ on the $K_4$ subgraph $\{1, 2, 3, 4\}$ (eliminating leg 5 via momentum conservation $\sum_{j \neq i} d_{ij} = 0$), introduce the three perfect-matching coordinates of $K_4$:
$$x = d_{12} + d_{34}, \quad u = d_{34} - d_{12}, \qquad y = d_{13} + d_{24}, \quad v = d_{24} - d_{13}, \qquad z = -(x + y) = d_{14} + d_{23}, \quad w = d_{23} - d_{14},$$
and the three matching products
$$A = d_{12} d_{34}, \qquad B = d_{13} d_{24}, \qquad C = d_{14} d_{23}, \qquad S_1 = A + B + C, \qquad \tilde{D} = C - A - B.$$

By exact symmetric polynomial identities on the on-shell massless 5-point variety:

1. **Leg-5 product ($P_4$):** Let $m_1 = xy - \tilde{D}$ and $\tilde{W}_{1/2} = m_1 - \tilde{D}$. Then
   $$P_{4,4} := 4 \prod_{j=1}^{4} d_{j5} = \tilde{W}_{1/2}^2 - (uv)^2.$$
2. **Quartic helicity numerator ($N_4$):** Let $\Delta = \tilde{D}^2 - 4AB$. Using $\tilde{W}_{1/2} - w^2 = -\frac{1}{2}(u^2 + v^2 + w^2)$ and $-H/2 = (\tilde{W}_{1/2} - w^2) - \frac{1}{2} S_1$, the sum of all 10 fourth powers collapses to
   $$N_4 := \frac{1}{4}\sum_{1 \le i < j \le 5} d_{ij}^4 = 4(-H/2)^2 - 3\Delta.$$
3. **Common-denominator 12-cycle numerator:** Clearing the single common denominator $P_{4,4} A B C$, the 12 unoriented 5-cycles combine into
   $$\text{num}_{\text{cyc}} = S_1 (z m_1 - uvw) + 2 z A B + (2C + S_1)(B x + A y).$$
4. **Final rational expression (single division):**
   $$S_5 = 1728 \, \frac{N_4 \, \text{num}_{\text{cyc}}}{P_{4,4} \, A B C}.$$

### Stage Breakdown (`n5.slp`)

| Stage | Description | Ops |
|---|---|---:|
| `dots` | Five Lorentz dot products $d_{12}, d_{34}, d_{13}, d_{24}, d_{14}$ | 35 |
| `setup` | $K_4$ matching sums/differences $x, u, y, v, z, d_{23}, w$ | 7 |
| `match` | Matching products $A, B, C$ | 3 |
| `shared` | $A+B$, $S_1$, $\tilde{D}$, $AB$, $xy$, $\frac{1}{2}S_1$ | 6 |
| `P4` | $m_1$, $\tilde{W}_{1/2}$, $uv$, $P_{4,4} = \tilde{W}_{1/2}^2 - (uv)^2$ | 6 |
| `N4` | $\Delta$, $-R/2$, $-H/2$, $N_4 = 4(-H/2)^2 - 3\Delta$ | 9 |
| `num_cyc` | Common-denominator 12-cycle numerator | 12 |
| `final` | $ABC$, $P_{4,4} ABC$, $N_4 \cdot \text{num}_{\text{cyc}}$, single `div`, scale by 1728 | 5 |
| **Total** | | **83** |

---

## 3. Mathematical Architecture of `n6.slp` (2,227 Operations)

For six gluons, tree-level amplitudes split into 30 MHV / $\overline{\text{MHV}}$ helicity configurations and 20 NMHV configurations (10 parity-conjugate pairs). Our SLP exploits six layered exact algebraic reductions derived strictly from pre-`2026-11-03` literature:

### Stage 1 (137 ops): $SL(2,\mathbb{C})$ Möbius Spinor Gauge ($Z_0=0, Z_1=1, Z_5=\infty, W_0=1$)
- Eliminates leg 5 (0-indexed leg 4) momenta via momentum conservation and fixes an $SL(2,\mathbb{C})$ projective frame sending $(\lambda_0, \lambda_1, \lambda_5) \mapsto (0, 1, \infty)$ with scale gauge $W_0 = 1$.
- Every remaining angle bracket reduces to a linear difference $Z_i - Z_j$ (or $1$ for leg 5) in the Möbius coordinates $Z_j = x_j + i y_j$, with $s_{ij} = \sigma_i \sigma_j W_i W_j |Z_i - Z_j|^2$ ($\sigma_j = -1$ for incoming legs $0, 1$ and $+1$ for outgoing legs $2, 3, 4, 5$).
- Shares $c_{s,j} = x_j(x_j - 1) + y_j^2$ across angle brackets and Mandelstam invariants (`1a`: 85 ops; `1b`: 52 ops).

### Stage 2 (205 ops): Analytic $\text{MHV}_6 + \overline{\text{MHV}}_6$ Colour Sum (Leading 60-Cycle + 3-Matching DDM Subleading $1/N_c^2$)
- **Stage `2a_sum_s4` (43 ops):** Evaluates $\sum_{i < j} s_{ij}^4$ in Möbius coordinates using $s_{05}^4 = W_5^4$ and $s_{15}^4 = s_{01}^4 \cdot s_{05}^4$.
- **Stage `2b_lead60` (61 ops):** Evaluates the leading-colour 60-cycle sum $\sum_{\text{60 cycles}} |A_{\text{PT}}(\text{cyc})|^2$ (Mangano, Parke & Xu, 1988; Mangano & Parke, 1991, Appendix D) via a zero-inversion bipartite Hamiltonian-path decomposition on $B = \{0, 1, 4\}$, $A = \{2, 3\}$.
- **Stage `2c_ddm_sub_final` (101 ops):** Evaluates the exact subleading $O(1/N_c^2)$ colour contraction derived directly from **Mangano & Parke (1991, *Phys. Rep.* 200, 301–367, Appendix D; `hep-th/0509223`)**, **Del Duca, Dixon & Maltoni (2000, `hep-ph/9910563`)**, and **Parke & Taylor (1986)**:
  1. In the $SU(N_c)$ single-trace / DDM decomposition, $C_6(N_c) = N_c^2(N_c^2 - 1)(N_c^2 A_{\text{lead}} + B_{\text{sub}})$, where $A_{\text{lead}} = 2 K^T K$ reproduces the leading 60-cycle sum and the $24 \times 24$ subleading DDM matrix $B_{\text{sub}}$ has entries in $\{0, 24\}$ with exactly **5 nonzero neighbors** per ordering $\sigma = (a, b, c, d)$:
     $$N_B(a, b, c, d) = \{(c,d,a,b),\, (c,d,b,a),\, (d,c,a,b),\, (d,c,b,a),\, (d,b,c,a)\}.$$
     (Equivalently, in Mangano & Parke 1991, Appendix D, the subleading term is $\frac{2}{N_c^2}\sum_{\sigma \in S_5} m(1,\sigma)^*[m(1,\sigma_2,\sigma_4,\sigma_1,\sigma_5,\sigma_3)+m(1,\sigma_4,\sigma_2,\sigma_5,\sigma_1,\sigma_3)+m(1,\sigma_2,\sigma_5,\sigma_3,\sigma_1,\sigma_4)]$.)
  2. Summing the 5 Parke–Taylor neighbor amplitudes in Möbius coordinates ($Z_0=0, Z_1=1, Z_5=\infty$) by elementary partial fractions yields a single rational monomial:
     $$Q(a,b,c,d) = \sum_{\tau \in N_B(a,b,c,d)} \text{PT}(0,\tau,5) = \frac{-Z_a}{Z_c Z_d (Z_a - Z_c)(Z_a - Z_d)(Z_b - Z_d)}.$$
  3. Clearing the common denominator $\Delta_2 = \prod_{0 \le i < j \le 4} |Z_j - Z_i|^2 = \Delta_{2,\text{div4}} \cdot P_4$ and grouping the 24 orderings into the **3 perfect matchings** $(1, k \mid i, j)$ of $\{1, 2, 3, 4\}$ (with $m_1 = \langle 12 \rangle \langle 34 \rangle$, $m_2 = \langle 13 \rangle \langle 24 \rangle$, and $m_3 = m_2 - m_1 = \langle 14 \rangle \langle 23 \rangle$ by Schouten) gives:
     $$\Delta_2 \left(A_{\text{PT}}^\dagger B_{\text{sub}} A_{\text{PT}}\right) = 24 \Big[ |m_2|^2 \operatorname{Re}(tC_1) + |m_1|^2 \operatorname{Re}(tC_2) + \operatorname{Re}\!\big(\overline{m_1} m_2 \, (tC_3 - tC_2 - \overline{tC_1})\big) \Big],$$
     where each matching bilinear form $tC_k$ evaluates in $(x_k, y_k)$ real/imaginary coordinates using $|z_i|^2, |z_j|^2, |z_i - z_j|^2$ already available from Stage `2b_lead60`. Combining `3 * num_div4 + 4 * (sub_poly / P4)` over `Delta2_div4` yields the exact $SU(3)$ MHV$_6$ colour sum.

### Stage 3a (403 ops): Veronese-5 Helicity-Summed NMHV Bilinear Tensor $S_{\text{mat}}$
- All 10 parity pairs of NMHV colour-ordered amplitudes share the 3-partition $\{2, 3, 4\} \mid \{0, 1, 5\}$ under which every BCFW (Britto, Cachazo, Feng & Witten, 2005) 3-term amplitude is a linear form in 5 spinor-helicity invariants.
- Summing $|A_h|^2$ over all 10 NMHV helicity pairs *before* colour expansion compresses all 20 NMHV helicities into a single **$5 \times 5$ real symmetric matrix $S_{\text{mat}}$** via exact triplet cancellation $\text{TC}_{13} = \frac{1}{2}(\sum_g \tilde{N}_g) h_2$, norm identity $3\sum_g \tilde{N}_g^2 = (\sum_g \tilde{N}_g)^2 + 2 r_s^2 |h_2|^2$, row/column-sum theorem $\sum_g D_{g,d} = \sum_d D_{g,d} = -s_{234}^2$, affine collapse $v_I = (W_1 + 1) v_{III} - s_{234}\langle bc \rangle$, and double zero-sum reduction. (4 ops in `3a2_p_dab_v` are shared automatically via CSE with Stage `2c_ddm_sub_final`.)

### Stage 3c (87 ops): Exact 4D KLT Rank-4 Reduction ($4 \to 6$ BCJ Basis)
- By the Bern–Carrasco–Johansson (BCJ) relations (Bern, Carrasco & Johansson, 2008), the 24 DDM orderings span a 6-dimensional subspace. In 4D, the $6 \times 6$ Kawai–Lewellen–Tye (KLT) momentum kernel (Kawai, Lewellen & Tye, 1986) for the 6-point NMHV sector has **rank 4**, reducing the NMHV colour-sum basis from 6 to 4 real columns via exact momentum-conservation collapse and KLT–$v_{II}$ linear identities.

### Stage 3b (191 ops): Four-Ordering 2-Term BCFW Veronese Matrix $F_{b4}$ ($4 \times 5$)
- Evaluates only the 4 basis BCJ orderings into the $4 \times 5$ real Veronese coefficient matrix $F_{b4}$, separating the 2-term BCFW channels into 3 shared $x_4$-channels (`S2`) and 2 shared $x_2$-channels (`S3`), cancelling $q_h = (W_1 + 1) a + 1$ and $1/(4 r_s)$, and factoring common complex phases as $(1, t_i)$.

### Stage 3d (258 ops): Direct-Div LU($F_{b4}$), Direct $M = U_F S_{\text{mat}} U_F^T$, Div-$LDL^T(M)$, and KLT Lift
- Factors $F_{b4} = L_F U_F$ (absorbing row denominators into $L_F$), forms $M = U_F S_{\text{mat}} U_F^T$ directly, computes $M = L_M D_M L_M^T$ via direct divisions, recovers the triangular rank-4 basis $L_4$ and diagonal weights $D_4$ (pulling a global $\lambda_{f1}^2$ factor into Stage 3f2), and lifts the 4 sparse triangular columns of $L_4$ to 6-vectors via the 2 KLT rows.

### Stage 3e (349 ops): 3-Step BCJ Expansion ($6 \to 24$) on the 4 Sparse Columns
- Expands each of the 4 sparse BCJ 6-vectors to all 24 DDM orderings in 3 exact BCJ steps, sharing a 57-op precomputed table of rational BCJ coefficients across all 4 vectors.

### Stage 3f (597 ops): $V_4 \triangleleft S_4$ Walsh–Hadamard 8-Bucket $C_6$ Colour Contraction
- Exploits the invariance of the $24 \times 24$ $SU(3)$ DDM colour matrix $C_6$ under the normal Klein four-group $V_4 \triangleleft S_4$ acting on the four middle legs $\{2, 3, 4, 5\}$. A 4-point Walsh–Hadamard transform (WHT) on each of the six $V_4$-cosets block-diagonalizes $C_6$ into $M_0$ and three isomorphic blocks $M_1 \cong M_2 \cong M_3$. Indefinite rank-3 mixing in $M_0$ and weight-6 sharing in $M_1, M_2, M_3$ collapse $v^T C_6 v / 90$ identically into **8 rational-weight buckets** (`[27/5, -66/5, 48/5, 9, 6, 9/5, 18, -12]`), evaluated across the 4 vectors in 526 ops (`3f1`), followed by final contraction and scaling in 71 ops (`3f2`).

### Complete Stage Breakdown (`n6.slp`)

| Stage | Substage | Description | Ops | Subtotal |
|---|---|---|---:|---:|
| **1. Spinor Gauge** | `1a_wz_mobius` | $SL(2,\mathbb{C})$ Möbius coordinates ($W_0=1$ gauge) | 85 | |
| | `1b_ang_and_sm` | Angle brackets & Mandelstams via shared $c_{s,j}$ | 52 | **137** |
| **2. $\text{MHV}_6$** | `2a_sum_s4` | $\sum s_{ij}^4$ with $s_{15}^4 = s_{01}^4 s_{05}^4$ | 43 | |
| | `2b_lead60` | Zero-inversion bipartite Hamiltonian-path 60-cycle sum | 61 | |
| | `2c_ddm_sub_final` | 3-matching DDM 5-neighbor $1/N_c^2$ subleading contraction & MHV assembly | 101 | **205** |
| **3a. Veronese-5 $S_{\text{mat}}$** | `3a1_setup` – `3a6_assemble_S` | Helicity-summed $5 \times 5$ real symmetric NMHV tensor | 403 | **403** |
| **3c. 4D KLT** | `3c_KLT` | Exact 4D KLT $4 \to 6$ linear lift rows | 87 | **87** |
| **3b. BCFW $F_{b4}$** | `3b1_S3`, `3b2_S2_and_F` | 4-ordering 2-term BCFW $4 \times 5$ Veronese matrix | 191 | **191** |
| **3d. Rank-4 Factor** | `3d1_LU_F` – `3d5_row45` | LU($F_{b4}$), $M = U_F S U_F^T$, $LDL^T(M)$, $L_4$, KLT lift | 258 | **258** |
| **3e. BCJ $6 \to 24$** | `3e1_setup` – `3e4_step3` | 3-step BCJ expansion on 4 sparse triangular columns | 349 | **349** |
| **3f. $C_6$ & Final** | `3f1_C6_quads`, `3f2_weights_final` | 8-bucket $V_4$ WHT $C_6$ quadratic form & final sum | 597 | **597** |
| **Total** | | | **2,227** | **2,227** |

---

## 4. Reproducibility & Independent Verification

All generators and verifiers use the **Python 3 standard library only** (zero external packages, zero floating-point arithmetic).

### Regenerate `submission/n5.slp` and `submission/n6.slp`
```bash
python3 src/generate.py
```

### Run Independent Exact Rational ($\mathbb{Q}[i]$) + Multi-Prime ($\mathbb{F}_p[i]$) Verification
```bash
python3 src/verify_exact.py
```
This script independently verifies (from scratch, in ~10 seconds):
1. **Strict SLP format validation**: ASCII-only, max 400 chars/line, single assignment, no input redefinitions, constant bounds $|\text{num}|, \text{den} < 2^{64}$, formal degree bound $< 2^{64}$, and 0 dead assignments.
2. **First-principles $SU(3)$ DDM colour matrices ($C_4, C_5, C_6$)** from $U(N_c)$ trace-loop contraction, plus an **exact algebraic proof on all 300 basis/pair vectors** ($e_i$ and $e_i + e_j$) that the 8-bucket $V_4$ WHT quadratic form equals $\frac{1}{90} v^T C_6 v$ identically on $\mathbb{R}^{24}$.
3. **Exact rational $\mathbb{Q}[i]$ (`fractions.Fraction`, zero floats) checks**:
   - $n = 4$ self-check against $S_4 = 1152(3 - tu/s^2 - us/t^2 - st/u^2)$, Parke–Taylor MHV, Ward gauge invariance, and 0/1-minus vanishing (`exact diff = 0`).
   - Exact equivalence of **Mangano & Parke (1991, Appendix D)**, the $SU(3)$ DDM colour sum, and the **3-matching DDM subleading $\text{MHV}_6$ contraction** (`exact diff = 0`).
   - Exact $\mathbb{Q}[i]$ Berends–Giele verification of `submission/n5.slp` (2 points) and `submission/n6.slp` (1 point) on rational Householder unitary kinematics (`exact diff = 0`).
4. **Independent multi-prime 160-bit $\mathbb{F}_p[i]$ ($p \equiv 7 \pmod 8$) Berends–Giele checks** across 3 fresh random primes (all $2^n$ helicities and full polarisation vectors) for both `n5.slp` and `n6.slp`.

---

## 5. Repository Structure

```text
.
├── README.md                              # Mathematical derivation, results, and reproducibility guide
├── log.md                                 # Chronological research & optimization log
├── check_output.txt                       # Verbatim official check.py outputs (dual- and single-track)
├── submission/
│   ├── n5.slp                             # 83-op straight-line program for S_5 (gg -> ggg)
│   └── n6.slp                             # 2,227-op straight-line program for S_6 (gg -> gggg)
├── src/
│   ├── slp2.py                            # Self-contained SLP compiler (lazy scale/negation, CSE, DCE)
│   ├── build_n5.py                        # Exact generator for submission/n5.slp (83 ops)
│   ├── build_n6.py                        # Exact generator for submission/n6.slp (2,227 ops)
│   ├── generate.py                        # Entry point generating both submission SLPs
│   └── verify_exact.py                    # Independent Q[i] + F_p[i] Berends-Giele & colour verifier
└── trace/
    ├── trajectory.jsonl                   # Redacted main coordinator session (incl. Stage 2c revision)
    ├── subagent_n5_a187bd0f.jsonl         # Redacted subagent trace: n5 optimization (113 -> 83 ops)
    ├── subagent_n6_arch_2defd5e2.jsonl    # Redacted subagent trace: n6 architecture (2,561 -> 2,433 ops)
    ├── subagent_n6_3abcd_7e58a869.jsonl   # Redacted subagent trace: n6 Stages 3a-3d (-164 ops)
    └── subagent_n6_12ef_aecb9ae0.jsonl    # Redacted subagent trace: n6 Stages 1, 2b, 3e, 3f (-70 ops)
```

---

## 6. Primary Literature References (All Pre-`2026-11-03`)

1. S. J. Parke and T. R. Taylor, *Amplitude for $n$-Gluon Scattering*, Phys. Rev. Lett. **56**, 2459–2460 (1986), DOI: `10.1103/PhysRevLett.56.2459`.
2. H. Kawai, D. C. Lewellen, and S.-H. H. Tye, *A Relation Between Tree Amplitudes of Closed and Open Strings*, Nucl. Phys. B **269**(1), 1–23 (1986), DOI: `10.1016/0550-3213(86)90362-7`.
3. F. A. Berends and W. T. Giele, *The Six Gluon Process as an Example of Weyl–Van Der Waerden Spinor Calculus*, Nucl. Phys. B **294**, 700–732 (1987); and *Recursive calculations for processes with $n$ gluons*, Nucl. Phys. B **306**(4), 759–808 (1988), DOI: `10.1016/0550-3213(88)90442-7`.
4. M. L. Mangano, S. J. Parke, and Z. Xu, *Duality and Multi-Gluon Scattering*, Nucl. Phys. B **298**, 653–672 (1988); and M. L. Mangano and S. J. Parke, *Multi-Parton Amplitudes in Gauge Theories*, Phys. Rep. **200**, 301–367 (1991), `hep-th/0509223` (Appendix D).
5. R. Kleiss and H. Kuijf, *Multi-gluon cross-sections and five jet production at hadron colliders*, Nucl. Phys. B **312**(3), 616–644 (1989), DOI: `10.1016/0550-3213(89)90572-5`.
6. V. Del Duca, L. J. Dixon, and F. Maltoni, *New Color Decompositions for Gauge Amplitudes at Tree and Loop Level*, Nucl. Phys. B **571**, 51–70 (2000), `hep-ph/9910563`.
7. R. Britto, F. Cachazo, B. Feng, and E. Witten, *Direct Proof of Tree-Level Recursion Relation in Yang-Mills Theory*, Phys. Rev. Lett. **94**, 181602 (2005), `hep-th/0501052`.
8. Z. Bern, J. J. M. Carrasco, and H. Johansson, *New Relations for Gauge-Theory Amplitudes*, Phys. Rev. D **78**, 085011 (2008), `arXiv:0805.3993`.
