# Exact Straight-Line Programs for Five- and Six-Gluon Tree-Level Squared Matrix Elements ($S_5$ and $S_6$) in $SU(3)$ QCD

**OpenPhysics-Bench Problem 42 (`gluon-amplitude-slp`) — Dual-Track Solution**

This repository provides self-contained, zero-approximation generators and independent exact rational ($\mathbb{Q}[i]$) + finite-field ($\mathbb{F}_p[i]$) verification scripts for the colour- and helicity-summed tree-level squared matrix elements of pure-gluon scattering in $SU(3)$ QCD ($g_s = 1$, $\mathrm{Tr}(t^a t^b) = \frac{1}{2}\delta^{ab}$, no initial-state averaging, no identical-particle symmetry factor):

- **Main Track (`submission/n6.slp`) — $gg \to gggg$ ($S_6$)**: **2,150 real arithmetic operations** (formal degree bound $7{,}482{,}078{,}491{,}357 < 2^{64}$, zero dead code).
- **Calibration Track (`submission/n5.slp`) — $gg \to ggg$ ($S_5$)**: **83 real arithmetic operations** (formal degree bound $20 < 2^{64}$, zero dead code).

---

## 1. Summary of Results & Official Checker Verdict

| Track | Baseline $B$ (AI Search) | Built-in Record $R$ | Strong Target $T$ | **This Solution** | Reduction vs. $R$ | Track Score $v$ | Formal Degree Bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`n6.slp` ($S_6$, 80%)** | 1,552,103 | 4,323 | 1,080 | **2,150** | **$-2{,}173$ ($-50.27\%$)** | **65.2517** | $7{,}482{,}078{,}491{,}357$ |
| **`n5.slp` ($S_5$, 20%)** | 86,036 | 113 | 80 | **83** | **$-30$ ($-26.55\%$)** | **92.5383** | $20$ |
| **Combined Weighted Score** | 0.0000 | 30.0000 | 100.0000 | **70.7090** | **Grade A / L3** | **70.7090** | `< 2^64` |

### Operation-Type Breakdown

| File | Total Ops | `add` | `sub` | `mul` | `div` | `neg` | Dead Ops |
|---|---:|---:|---:|---:|---:|---:|---:|
| `submission/n5.slp` | **83** | 18 | 19 | 45 | 1 | 0 | 0 |
| `submission/n6.slp` | **2,150** | 594 | 520 | 907 | 129 | 0 | 0 |

### Verbatim Official `check.py` Output

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 70.709, "cost_n6": 2150, "cost_n5": 83, "track_scores": {"n6": 65.2517, "n5": 92.5383}, "records_version": "732569e3ac6c", "message": "n6.slp correct, 2150 operations (degree bound 7482078491357); n5.slp correct, 83 operations (degree bound 20) | track scores n6 65.2517, n5 92.5383 | 1.0s | using built-in records (records file not present)"}
```

Full multi-round dual-track and single-track checker outputs are archived verbatim in [`check_output.txt`](check_output.txt).

---

## 2. Mathematical Derivation of `n5.slp` (83 Operations)

For five gluons, every non-vanishing tree helicity configuration is MHV or $\overline{\text{MHV}}$ (Parke & Taylor, 1986). Using the Del Duca–Dixon–Maltoni (DDM) colour decomposition (Del Duca, Dixon & Maltoni, 2000) and the Kleiss–Kuijf (KK) relations (Kleiss & Kuijf, 1989), the $SU(3)$ colour- and helicity-summed squared matrix element collapses identically to the Berends–Giele–Kuijf cyclic sum over the 12 unoriented 5-cycles of $K_5$:
$$S_5 = 2 (N_c^2 - 1) N_c^3 \left(\sum_{1 \le i < j \le 5} s_{ij}^4\right) \frac{1}{2} \sum_{\sigma \in S_4 / \mathbb{Z}_2} \frac{1}{s_{1\sigma_2} s_{\sigma_2 \sigma_3} s_{\sigma_3 \sigma_4} s_{\sigma_4 \sigma_5} s_{\sigma_5 1}}, \qquad (N_c = 3).$$

Working directly in the five independent Lorentz dot products $d_{ij} = p_i \cdot p_j = s_{ij}/2$ on the $K_4$ subgraph $\{1, 2, 3, 4\}$ (omitting leg 5 via momentum conservation $\sum_{j \neq i} d_{ij} = 0$), introduce the three perfect-matching coordinates of $K_4$:
$$x = d_{12} + d_{34}, \quad u = d_{34} - d_{12}, \qquad y = d_{13} + d_{24}, \quad v = d_{24} - d_{13}, \qquad z = -(x + y) = d_{14} + d_{23}, \quad w = d_{23} - d_{14},$$
and the three matching products
$$A = d_{12} d_{34}, \qquad B = d_{13} d_{24}, \qquad C = d_{14} d_{23}, \qquad S_1 = A + B + C, \qquad \tilde{D} = C - A - B.$$

By exact symmetric polynomial identities on the on-shell massless 5-point variety:

1. **Leg-5 product ($P_4$):** Let $m_1 = xy - \tilde{D}$ and $\tilde{W}_{1/2} = m_1 - \tilde{D}$. Then the four dot products involving leg 5 satisfy
   $$P_{4,4} := 4 \prod_{j=1}^{4} d_{j5} = \tilde{W}_{1/2}^2 - (uv)^2.$$
2. **Quartic helicity numerator ($N_4$):** Let $\Delta = \tilde{D}^2 - 4AB$. Using the exact identity $\tilde{W}_{1/2} - w^2 = -\frac{1}{2}(u^2 + v^2 + w^2)$ and $-H/2 = (\tilde{W}_{1/2} - w^2) - \frac{1}{2} S_1$, the sum of all 10 fourth powers collapses to
   $$N_4 := \frac{1}{4}\sum_{1 \le i < j \le 5} d_{ij}^4 = 4(-H/2)^2 - 3\Delta.$$
3. **Common-denominator 12-cycle numerator:** Clearing the single common denominator $P_{4,4} A B C$, the 12 unoriented 5-cycles combine into a compact degree-3 polynomial in $(x, y, z, u, v, w, A, B, C)$ sharing $m_1$, $uv$, $AB$, and $\frac{1}{2} S_1$:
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

## 3. Mathematical Architecture of `n6.slp` (2,150 Operations)

For six gluons, tree-level amplitudes split into 30 MHV / $\overline{\text{MHV}}$ helicity configurations and 20 NMHV configurations (10 parity-conjugate pairs). Computing $S_6$ directly over all 24 DDM orderings and 20 NMHV helicities would require evaluating hundreds of rational spinor functions. Instead, our SLP exploits six layered exact algebraic reductions:

### Stage 1 (137 ops): $SL(2,\mathbb{C})$ Möbius Spinor Gauge ($Z_0=0, Z_1=1, Z_5=\infty, W_0=1$)
- Eliminates leg 5 (0-indexed leg 4) momenta via momentum conservation and fixes an $SL(2,\mathbb{C})$ projective frame sending $(\lambda_0, \lambda_1, \lambda_5) \mapsto (0, 1, \infty)$ with scale gauge $W_0 = 1$.
- Every remaining angle bracket reduces to a linear difference $Z_i - Z_j$ (or $1$ for leg 5) in the real/imaginary Möbius coordinates $Z_j = x_j + i y_j$, with $s_{ij} = \sigma_i \sigma_j W_i W_j |Z_i - Z_j|^2$ (where $\sigma_j = -1$ for incoming legs $0, 1$ and $+1$ for outgoing legs $2, 3, 4, 5$).
- Shares $c_{s,j} = x_j(x_j - 1) + y_j^2$ across angle brackets and Mandelstam invariants (`1a`: 85 ops; `1b`: 52 ops).

### Stage 2 (124 ops): Analytic $\text{MHV}_6 + \overline{\text{MHV}}_6$ Colour Sum
- Evaluates the quartic helicity sum $\sum_{i < j} s_{ij}^4$ in Möbius coordinates using $s_{05}^4 = W_5^4$ and the identity $s_{15}^4 = s_{01}^4 \cdot s_{05}^4$ (`2a`: 43 ops).
- Contracts the 60 unoriented 6-cycles of $K_6$ with the exact $SU(3)$ colour weights via a zero-inversion bipartite Hamiltonian-path decomposition on $B = \{0, 1, 4\}$, $A = \{2, 3\}$ (`2b`: 61 ops) plus a symmetric distance identity for the reduced subleading denominator $D_{\text{red},2}$ (`2c`: 20 ops).

### Stage 3a (407 ops): Veronese-5 Helicity-Summed NMHV Bilinear Tensor $S_{\text{mat}}$
- All 10 parity pairs of NMHV colour-ordered amplitudes share a 3-partition $\{2, 3, 4\} \mid \{0, 1, 5\}$ under which every BCFW (Britto, Cachazo, Feng & Witten, 2005) 3-term amplitude is a linear form in 5 real/complex spinor-helicity basis invariants (a 5-dimensional Veronese lift across the 10 helicity pairs).
- Summing $|A_h|^2$ over all 10 NMHV helicity pairs *before* expanding to the 24 colour orderings compresses all 20 NMHV helicities into a single **$5 \times 5$ real symmetric positive-semidefinite matrix $S_{\text{mat}}$**!
- Exact algebraic reductions in Stage 3a include:
  - Triplet cancellation $\text{TC}_{13} = \frac{1}{2}(\sum_g \tilde{N}_g) h_2$,
  - Norm identity $3\sum_g \tilde{N}_g^2 = (\sum_g \tilde{N}_g)^2 + 2 r_s^2 |h_2|^2$,
  - Row/column-sum theorem $\sum_g D_{g,d} = \sum_d D_{g,d} = -s_{234}^2$,
  - Affine collapse $v_I = (W_1 + 1) v_{III} - s_{234} \langle bc \rangle$ and double zero-sum elimination on $v_{II}, v_{III}$.

### Stage 3c (87 ops): Exact 4D KLT Rank-4 Reduction ($4 \to 6$ BCJ Basis)
- By the Bern–Carrasco–Johansson (BCJ) relations (Bern, Carrasco & Johansson, 2008), the 24 DDM orderings span a 6-dimensional subspace. Moreover, in four spacetime dimensions, the $6 \times 6$ Kawai–Lewellen–Tye (KLT) momentum kernel (Kawai, Lewellen & Tye, 1986) for the six-point NMHV sector has **rank 4** (two exact 4D Gram-determinant null relations among the 6 BCJ amplitudes).
- Expressing the remaining 2 BCJ amplitudes as exact real linear combinations of 4 chosen BCJ basis orderings reduces the NMHV colour-sum matrix from $6 \times 6$ to $4 \times 4$, using momentum-conservation collapse of $w_Z / m_{0c}$ (sharing $s_{04} + W_5$ with $s_{045}$) and exact KLT–$v_{II}$ identities $w_4 = w_1 + w_3 - w_2 + v_{II,3}$ and $w_5 = w_1 + w_3 - w_0 - v_{II,2}$.

### Stage 3b (191 ops): Four-Ordering 2-Term BCFW Veronese Matrix $F_{b4}$ ($4 \times 5$)
- Evaluates only the 4 basis BCJ orderings into the $4 \times 5$ real Veronese coefficient matrix $F_{b4}$, separating the 2-term BCFW channels into 3 shared $x_4$-channels (`S2`) and 2 shared $x_2$-channels (`S3`), cancelling $q_h = (W_1 + 1) a + 1$ and $1/(4 r_s)$, and factoring common complex phases as $(1, t_i)$.

### Stage 3d (258 ops): Direct-Div LU($F_{b4}$), Direct $M = U_F S_{\text{mat}} U_F^T$, Div-$LDL^T(M)$, and KLT Lift
- Rather than forming the dense $24 \times 24$ helicity-summed Gram matrix $G = \sum_h A_h A_h^\dagger$ explicitly, we factor $F_{b4} = L_F U_F$ (absorbing row denominators directly into $L_F$), form the $4 \times 4$ symmetric congruence $M = U_F S_{\text{mat}} U_F^T$ directly without factoring $S_{\text{mat}}$, compute its exact $LDL^T$ factorization $M = L_M D_M L_M^T$ using direct divisions, and recover the triangular rank-4 basis $L_4$ and diagonal weights $D_4$ (with a global $\lambda_{f1}^2$ factor pulled out to Stage 3f2).
- The 4 sparse lower-triangular columns of $L_4$ are then lifted via the 2 KLT rows to 4 sparse 6-vectors (`v6_list`).

### Stage 3e (349 ops): 3-Step BCJ Expansion ($6 \to 24$) on the 4 Sparse Columns
- Expands each of the 4 sparse BCJ 6-vectors to all 24 DDM orderings in 3 exact BCJ steps (moving leg 1 past 1, 2, and 3 middle legs), sharing a 57-op precomputed table of rational BCJ coefficients across all 4 vectors.

### Stage 3f (597 ops): $V_4 \triangleleft S_4$ Walsh–Hadamard 8-Bucket $C_6$ Colour Contraction
- The $24 \times 24$ $SU(3)$ DDM colour matrix $C_6$ is invariant under the normal Klein four-group $V_4 = \{e, (23)(45), (24)(35), (25)(34)\} \triangleleft S_4$ acting on the four middle legs $\{2, 3, 4, 5\}$.
- Applying a 4-point Walsh–Hadamard transform (WHT) to each of the six $V_4$-cosets block-diagonalizes $C_6$ into four $6 \times 6$ blocks: $M_0$ (trivial $V_4$-character) and three isomorphic blocks $M_1 \cong M_2 \cong M_3$ (nontrivial characters).
- Using an indefinite rank-3 factorization in $M_0$ and weight-6 sharing across the $M_1, M_2, M_3$ blocks collapses $v^T C_6 v / 90$ identically into **8 rational-weight buckets** (`weights = [27/5, -66/5, 48/5, 9, 6, 9/5, 18, -12]`), evaluated across the 4 vectors in 526 ops (`3f1`), followed by the final $D_4$-weighted contraction, MHV sum, and overall scaling in 71 ops (`3f2`).

### Complete Stage Breakdown (`n6.slp`)

| Stage | Substage | Description | Ops | Subtotal |
|---|---|---|---:|---:|
| **1. Spinor Gauge** | `1a_wz_mobius` | $SL(2,\mathbb{C})$ Möbius coordinates ($W_0=1$ gauge) | 85 | |
| | `1b_ang_and_sm` | Angle brackets & Mandelstams via shared $c_{s,j}$ | 52 | **137** |
| **2. $\text{MHV}_6$** | `2a_sum_s4` | $\sum s_{ij}^4$ with $s_{15}^4 = s_{01}^4 s_{05}^4$ | 43 | |
| | `2b_lead60` | Zero-inversion bipartite Hamiltonian-path 60-cycle sum | 61 | |
| | `2c_Dred2_final` | Symmetric distance $D_{\text{red},2}$ & MHV assembly | 20 | **124** |
| **3a. Veronese-5 $S_{\text{mat}}$** | `3a1_setup` – `3a6_assemble_S` | Helicity-summed $5 \times 5$ real symmetric NMHV tensor | 407 | **407** |
| **3c. 4D KLT** | `3c_KLT` | Exact 4D KLT $4 \to 6$ linear lift rows | 87 | **87** |
| **3b. BCFW $F_{b4}$** | `3b1_S3`, `3b2_S2_and_F` | 4-ordering 2-term BCFW $4 \times 5$ Veronese matrix | 191 | **191** |
| **3d. Rank-4 Factor** | `3d1_LU_F` – `3d5_row45` | LU($F_{b4}$), $M = U_F S U_F^T$, $LDL^T(M)$, $L_4$, KLT lift | 258 | **258** |
| **3e. BCJ $6 \to 24$** | `3e1_setup` – `3e4_step3` | 3-step BCJ expansion on 4 sparse triangular columns | 349 | **349** |
| **3f. $C_6$ & Final** | `3f1_C6_quads`, `3f2_weights_final` | 8-bucket $V_4$ WHT $C_6$ quadratic form & final sum | 597 | **597** |
| **Total** | | | **2,150** | **2,150** |

---

## 4. Reproducibility & Independent Verification

All generators and verifiers use the **Python 3 standard library only** (no external packages, zero floating-point arithmetic).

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
2. **First-principles $SU(3)$ DDM colour matrices ($C_4, C_5, C_6$)** from $U(N_c)$ trace-loop contraction, plus an **exact algebraic proof on all 300 standard basis and pairwise-sum vectors** ($e_i$ and $e_i + e_j$) that the 8-bucket $V_4$ WHT quadratic form equals $\frac{1}{90} v^T C_6 v$ identically on $\mathbb{R}^{24}$.
3. **Exact rational $\mathbb{Q}[i]$ (`fractions.Fraction`, zero floats) Berends–Giele recursion** on exact rational massless momentum-conserving phase-space points constructed via rational Householder unitary maps $H(v) = I - 2 v v^\dagger / \|v\|^2$ with non-trivial rational unimodular little-group phases:
   - Self-checked at $n = 4$ against $S_4 = 1152(3 - tu/s^2 - us/t^2 - st/u^2)$, Parke–Taylor MHV, Ward gauge invariance, and 0/1-minus vanishing (`exact diff = 0`).
   - Verified `submission/n5.slp` on 2 exact rational points (`exact diff = 0`).
   - Verified `submission/n6.slp` on an exact rational point (`exact diff = 0`).
4. **Independent multi-prime 160-bit $\mathbb{F}_p[i]$ ($p \equiv 7 \pmod 8$) Berends–Giele checks** across 3 fresh random primes (all $2^n$ helicities and full polarisation vectors) for both `n5.slp` and `n6.slp`.

---

## 5. Repository Structure

```text
.
├── README.md                 # Mathematical derivation, results, and reproducibility guide
├── log.md                    # Chronological research & optimization log
├── check_output.txt          # Verbatim official check.py outputs (dual- and single-track)
├── submission/
│   ├── n5.slp                # 83-op straight-line program for S_5 (gg -> ggg)
│   └── n6.slp                # 2,150-op straight-line program for S_6 (gg -> gggg)
├── src/
│   ├── slp2.py               # Self-contained SLP compiler (lazy scale/negation, CSE, DCE)
│   ├── build_n5.py           # Exact generator for submission/n5.slp (83 ops)
│   ├── build_n6.py           # Exact generator for submission/n6.slp (2,150 ops)
│   ├── generate.py           # Entry point generating both submission SLPs
│   └── verify_exact.py       # Independent Q[i] + F_p[i] Berends-Giele & C_6 verifier
└── trace/
    └── trajectory.jsonl      # Redacted AI research trajectory
```

---

## 6. Primary Literature References

1. S. J. Parke and T. R. Taylor, *Amplitude for $n$-Gluon Scattering*, Phys. Rev. Lett. **56**, 2459–2460 (1986), DOI: `10.1103/PhysRevLett.56.2459`.
2. H. Kawai, D. C. Lewellen, and S.-H. H. Tye, *A Relation Between Tree Amplitudes of Closed and Open Strings*, Nucl. Phys. B **269**(1), 1–23 (1986), DOI: `10.1016/0550-3213(86)90362-7`.
3. F. A. Berends and W. T. Giele, *Recursive calculations for processes with $n$ gluons*, Nucl. Phys. B **306**(4), 759–808 (1988), DOI: `10.1016/0550-3213(88)90442-7`.
4. R. Kleiss and H. Kuijf, *Multi-gluon cross-sections and five jet production at hadron colliders*, Nucl. Phys. B **312**(3), 616–644 (1989), DOI: `10.1016/0550-3213(89)90572-5`.
5. V. Del Duca, L. J. Dixon, and F. Maltoni, *New Color Decompositions for Gauge Amplitudes at Tree and Loop Level*, Nucl. Phys. B **571**, 51–70 (2000), `hep-ph/9910563`.
6. R. Britto, F. Cachazo, B. Feng, and E. Witten, *Direct Proof of Tree-Level Recursion Relation in Yang-Mills Theory*, Phys. Rev. Lett. **94**, 181602 (2005), `hep-th/0501052`.
7. Z. Bern, J. J. M. Carrasco, and H. Johansson, *New Relations for Gauge-Theory Amplitudes*, Phys. Rev. D **78**, 085011 (2008), `arXiv:0805.3993`.
