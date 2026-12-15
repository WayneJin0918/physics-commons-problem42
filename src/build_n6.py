"""Exact 2,227-operation straight-line program generator for S_6 (gg -> gggg) in SU(3) QCD.

Architecture overview (all stages exact over Q and F_p[i], zero approximations;
derived strictly from pre-2026-11-03 primary physics literature):
  Stage 1 (137 ops): SL(2,C) Mobius gauge (Z_0=0, Z_1=1, Z_5=inf, W_0=1), eliminating leg 4
    momenta via momentum conservation, using direct-div scaled q_i/tzeta_i coordinates (85 ops)
    and shared cs_j = Re(Z_j)(Re(Z_j)-1) + Im(Z_j)^2 for angle brackets & Mandelstams (52 ops).
  Stage 2 (205 ops): Analytic MHV_6 via s15^4 = s01^4 * s05^4 (43 ops), zero-inversion Orbit-2
    bipartite (B={0,1,4}, A={2,3}) Hamiltonian-path leading 60-cycle sum (61 ops), and direct
    3-matching DDM 5-neighbor subleading 1/N_c^2 colour contraction (101 ops; Parke-Taylor 1986,
    Mangano-Parke 1991 Appendix D, Del Duca-Dixon-Maltoni 2000).
  Stage 3a (403 ops): Veronese-5 helicity-summed real symmetric 5x5 tensor S_mat across all 10
    NMHV helicity pairs using exact triplet identity TC13 = (1/2)*(sum tN_g)*h_2, norm identity
    3*sum(tN_g^2) = (sum tN_g)^2 + 2*r_s^2*|h_2|^2, dab row/col-sum theorem sum_g D_{g,d} =
    sum_d D_{g,d} = -s_{234}^2, affine v_I = (W_1+1)*v_III - s_{234}*<bc>, and double zero-sum
    reduction sum_v23.
  Stage 3c (87 ops): 4D KLT rank-4 reduction (4 -> 6 BCJ amplitudes) using exact momentum-
    conservation collapse of wZ_ang/m0c (sharing s_04 + W_5 with s_triple(0,4,5)) and exact
    KLT-v_II linear identities w_4 = w_1 + w_3 - w_2 + v_II[3], w_5 = w_1 + w_3 - w_0 - v_II[2].
  Stage 3b (191 ops): Four-ordering 2-term BCFW Veronese matrix F_b4 (4x5) using W_row
    separation of S2 (3 x4 channels) and S3 (2 x2 channels), exact qh=(W1+1)a+1 cancellation,
    (1, t_i) complex factoring, and 1/(4*r_s) cancellation in V1, V3.
  Stage 3d (258 ops): Direct-div LU(F_b4) with row-denominator absorption into L_F, direct
    M = U_F S_mat U_F^T (no UDU^T(S)), div-LDL^T(M), L_4 recovery (with global lam_f1^2 pulled
    out into Stage 3f2), and 4 -> 6 KLT lift.
  Stage 3e (349 ops): 3-step BCJ expansion 6 -> 24 on the 4 sparse triangular columns of L_4,
    with 57-op momentum-conservation setup.
  Stage 3f (597 ops): Exact 8-bucket S_4/V_4 WHT evaluation of the 24x24 SU(3) colour matrix C_6
    using indefinite rank-3 mixing in M0 and weight-6 sharing in M1 (526 ops), plus final
    contraction and scaling (71 ops).
"""
from __future__ import annotations

import itertools
from fractions import Fraction

from slp2 import SLP2, Val, cmul_and_conj, ddm_orderings, input_names, norm_val


def _ldlt_fast_div(g: SLP2, M: list[list[Val]], n: int):
    """Exact U = D*L LDL^T factorization using direct 1-op g.div (saves n-1 ops over g.inv)."""
    L = [[g.c(1 if r == c else 0) for c in range(n)] for r in range(n)]
    U = [[None] * n for _ in range(n)]
    D = [None] * n
    for j in range(n):
        s_diag = M[j][j]
        for k in range(j):
            s_diag = g.sub(s_diag, g.mul(L[j][k], U[j][k]))
        D[j] = s_diag
        for i in range(j + 1, n):
            s_ij = M[i][j]
            for k in range(j):
                s_ij = g.sub(s_ij, g.mul(L[i][k], U[j][k]))
            U[i][j] = s_ij
            L[i][j] = g.div(s_ij, s_diag)
    return L, D


def _eval_C6_quad_opt3(g: SLP2, x24: list[Val], ord_idx: dict) -> list[Val]:
    """8-bucket M0-indefinite + M1-weight-6-shared S_4 WHT for C_6 / 90.
    Weights: [27/5, -66/5, 48/5, 9, 6, 9/5, 18, -12].
    """
    V4 = [
        {1: 1, 2: 2, 3: 3, 4: 4},
        {1: 2, 2: 1, 3: 4, 4: 3},
        {1: 3, 2: 4, 3: 1, 4: 2},
        {1: 4, 2: 3, 3: 2, 4: 1},
    ]
    reps = [(0, 1) + perm + (5,) for perm in itertools.permutations([2, 3, 4])]
    y = [[None] * 6 for _ in range(4)]
    for r, rep in enumerate(reps):
        a0 = x24[ord_idx[(0, V4[0][rep[1]], V4[0][rep[2]], V4[0][rep[3]], V4[0][rep[4]], 5)]]
        a1 = x24[ord_idx[(0, V4[1][rep[1]], V4[1][rep[2]], V4[1][rep[3]], V4[1][rep[4]], 5)]]
        a2 = x24[ord_idx[(0, V4[2][rep[1]], V4[2][rep[2]], V4[2][rep[3]], V4[2][rep[4]], 5)]]
        a3 = x24[ord_idx[(0, V4[3][rep[1]], V4[3][rep[2]], V4[3][rep[3]], V4[3][rep[4]], 5)]]
        s01 = g.add(a0, a1); d01 = g.sub(a0, a1)
        s23 = g.add(a2, a3); d23 = g.sub(a2, a3)
        y[0][r] = g.add(s01, s23)
        y[1][r] = g.sub(s01, s23)
        y[2][r] = g.add(d01, d23)
        y[3][r] = g.sub(d01, d23)

    y0 = y[0]
    p0 = g.add(y0[0], y0[1]); m0 = g.sub(y0[0], y0[1])
    p1 = g.add(y0[2], y0[3]); m1 = g.sub(y0[3], y0[2])
    p2 = g.add(y0[4], y0[5]); m2 = g.sub(y0[4], y0[5])
    p01 = g.add(p0, p1); P_sum = g.add(p01, p2)
    u0 = g.sub(p0, p2); u1 = g.sub(p1, p2); P1 = g.sub(p0, p1)
    m01 = g.add(m0, m1); M_sum = g.add(m01, m2)
    v0 = g.sub(m0, m2); v1 = g.sub(m1, m2)

    b_27_5 = g.add(norm_val(g, g.scale(g.sq(P_sum), Fraction(125, 27))), g.sq(M_sum))
    b_m66_5 = g.add(g.mul(m0, m1), g.mul(m2, m01))
    t0 = g.sub(norm_val(g, g.scale(P1, Fraction(47, 24))), v1)
    t1 = g.add(norm_val(g, g.scale(u1, Fraction(47, 24))), v0)
    b_48_5 = g.add(g.mul(u0, t0), g.mul(u1, t1))

    perms_b = {
        1: (0, 1, 2, 4, 3, 5),
        2: (2, 3, 0, 5, 1, 4),
        3: (4, 5, 1, 3, 0, 2),
    }
    acc_9, acc_6, acc_9_5, acc_18, acc_m12 = [], [], [], [], []
    for chi in (1, 2, 3):
        yb = [y[chi][idx] for idx in perms_b[chi]]
        up = g.add(yb[0], yb[1]); um = g.sub(yb[0], yb[1])
        vp = g.add(yb[2], yb[3]); vm = g.sub(yb[2], yb[3])
        s = g.add(yb[4], yb[5])
        sp = g.add(up, vp)
        tp = g.add(sp, up)
        tm = g.sub(um, norm_val(g, g.scale(vm, 3)))
        acc_9.append(g.sq(sp))
        acc_6.append(g.mul(up, tp))
        acc_9_5.append(g.sq(tm))
        acc_6.append(g.mul(um, vm))
        acc_18.append(g.sq(s))
        acc_m12.append(g.mul(yb[4], yb[5]))

    return [
        b_27_5,
        b_m66_5,
        b_48_5,
        g.sum_list(acc_9),
        g.sum_list(acc_6),
        g.sum_list(acc_9_5),
        g.sum_list(acc_18),
        g.sum_list(acc_m12),
    ]


def build_n6() -> tuple[str, int, dict[str, int]]:
    g = SLP2(input_names(6))
    orders = ddm_orderings(6)
    ord_idx = {o: i for i, o in enumerate(orders)}

    # === STAGE 1a: Mobius W[0] = 1 Gauge (85 ops) ===
    g.set_stage("1a_wz_mobius")
    w5 = g.add(g.inp("p6_0"), g.inp("p6_3"))
    z5 = (g.div(g.inp("p6_1"), w5), g.div(g.inp("p6_2"), w5))
    w = {5: w5}
    q, wn = {}, {}
    for i in (0, 1, 2, 3):
        L = i + 1
        wi = g.add(g.inp(f"p{L}_0"), g.inp(f"p{L}_3"))
        w[i] = wi
        qi = (
            g.sub(g.inp(f"p{L}_1"), g.mul(wi, z5[0])),
            g.sub(g.inp(f"p{L}_2"), g.mul(wi, z5[1])),
        )
        q[i] = qi
        wn[i] = g.div(g.cnorm2(qi), wi)
    Wr_scale = wn[0]
    W = [g.c(1), None, None, None, None, None]
    for k in (1, 2, 3):
        W[k] = g.div(wn[k], Wr_scale)
    tzeta = {0: q[0]}
    for k in (1, 2, 3):
        tzeta[k] = (g.div(q[k][0], W[k]), g.div(q[k][1], W[k]))
    te = {k: g.csub(tzeta[k], tzeta[0]) for k in (1, 2, 3)}
    te1_n2 = g.cnorm2(te[1])
    inv_te1 = (g.div(te[1][0], te1_n2), g.neg(g.div(te[1][1], te1_n2)))
    W[4] = g.neg(g.add(g.add(g.c(1), W[1]), g.add(W[2], W[3])))
    w5_Wr = g.mul(w5, Wr_scale)
    W[5] = g.div(w5_Wr, te1_n2)

    Z = [g.c0(), g.c1(), g.cmul(te[2], inv_te1), g.cmul(te[3], inv_te1), None, None]
    wZ_conj = {2: g.cscale(g.conj(Z[2]), W[2]), 3: g.cscale(g.conj(Z[3]), W[3])}
    wZ_conj[4] = (
        g.neg(g.add(W[1], g.add(wZ_conj[2][0], wZ_conj[3][0]))),
        g.neg(g.add(wZ_conj[2][1], wZ_conj[3][1])),
    )
    Z[4] = (g.div(wZ_conj[4][0], W[4]), g.neg(g.div(wZ_conj[4][1], W[4])))

    # === STAGE 1b: Angle brackets & Mandelstams (52 ops) ===
    g.set_stage("1b_ang_and_sm")
    ang, ang_n2 = {}, {}
    for i in range(5):
        ang[(i, i)] = g.c0(); ang[(i, 5)] = g.c1(); ang[(5, i)] = (g.c(-1), g.c(0))
    ang[(5, 5)] = g.c0()
    ang[(0, 1)] = Z[1]; ang[(1, 0)] = g.cneg(Z[1])
    ang_n2[(0, 1)] = ang_n2[(1, 0)] = g.c(1)
    for j in (2, 3, 4):
        x1 = g.sub(Z[j][0], g.c(1))
        cs = g.add(g.mul(Z[j][0], x1), g.sq(Z[j][1]))
        ang[(0, j)] = Z[j]; ang[(j, 0)] = g.cneg(Z[j])
        ang_n2[(0, j)] = ang_n2[(j, 0)] = g.add(cs, Z[j][0])
        v1 = (x1, Z[j][1])
        ang[(1, j)] = v1; ang[(j, 1)] = g.cneg(v1)
        ang_n2[(1, j)] = ang_n2[(j, 1)] = g.sub(cs, x1)
    for i in (2, 3):
        for j in range(i + 1, 5):
            val = g.csub(Z[j], Z[i])
            n2 = g.cnorm2(val)
            ang[(i, j)] = val; ang[(j, i)] = g.cneg(val)
            ang_n2[(i, j)] = ang_n2[(j, i)] = n2
    W_pair, s_m = {}, {}
    for i in range(6):
        s_m[(i, i)] = g.c(0)
        for j in range(i + 1, 6):
            wp = g.mul(W[i], W[j])
            W_pair[(i, j)] = W_pair[(j, i)] = wp
            s_m[(i, j)] = s_m[(j, i)] = wp if j == 5 else g.mul(wp, ang_n2[(i, j)])

    # === STAGE 2: MHV_6 (leading 60-cycle + 3-matching DDM subleading 1/N_c^2) ===
    g.set_stage("2a_sum_s4")
    s01_4 = g.sq(g.sq(s_m[(0, 1)]))
    s05_4 = g.sq(g.sq(s_m[(0, 5)]))
    s4_terms = [s01_4, s05_4, g.mul(s01_4, s05_4)]
    for i in range(6):
        for j in range(i + 1, 6):
            if (i, j) not in ((0, 1), (0, 5), (1, 5)):
                s4_terms.append(g.sq(g.sq(s_m[(i, j)])))
    sum_s4 = g.sum_list(s4_terms)

    g.set_stage("2b_lead60")
    RA = ang_n2[(2, 3)]; E0, E1 = ang_n2[(1, 4)], ang_n2[(0, 4)]
    A0, B0 = ang_n2[(2, 0)], ang_n2[(3, 0)]
    A1, B1 = ang_n2[(2, 1)], ang_n2[(3, 1)]
    A4, B4 = ang_n2[(2, 4)], ang_n2[(3, 4)]
    S0 = g.add(A0, B0); P0 = g.mul(A0, B0)
    S1 = g.add(A1, B1); P1 = g.mul(A1, B1)
    S4 = g.add(A4, B4); P4 = g.mul(A4, B4)
    s4 = g.div(S4, P4)
    X0p = g.add(g.div(B1, B4), g.div(A1, A4))
    X1p = g.add(g.div(B0, B4), g.div(A0, A4))
    X4p = g.add(g.mul(A0, B1), g.mul(A1, B0))
    E1R = g.mul(E1, RA); E0R = g.mul(E0, RA); E01R = g.mul(E0, E1R)
    q4 = g.div(E01R, P4)
    P0E0 = g.mul(P0, E0); P1E1 = g.mul(P1, E1)
    RAp1 = g.add(RA, g.c(1))
    CX0 = g.add(g.mul(E1R, g.add(E0, S0)), g.mul(P0E0, g.add(RAp1, E1)))
    CX1 = g.add(g.mul(E0R, g.add(E1, S1)), g.mul(P1E1, g.add(RAp1, E0)))
    CX4 = g.add(g.mul(q4, g.add(g.c(1), S4)), g.add(RA, g.add(E0, E1)))
    CS0 = g.add(E1R, P0E0)
    CS1 = g.add(E0R, P1E1)
    CS4 = g.add(q4, g.c(1))
    num_div4 = g.sum_list([
        g.mul(CX0, X0p), g.mul(CX1, X1p), g.mul(CX4, X4p),
        g.mul(CS0, g.add(S1, g.mul(s4, P1))),
        g.mul(CS1, g.add(S0, g.mul(s4, P0))),
        g.mul(CS4, g.add(g.mul(S0, P1), g.mul(S1, P0))),
    ])
    Delta2_div4 = g.mul(g.mul(P0, P1), E01R)

    g.set_stage("2c_ddm_sub_final")
    # Subleading 1/N_c^2 MHV_6 colour contraction from Del Duca-Dixon-Maltoni (2000) /
    # Mangano-Parke (1991, Appendix D) and Parke-Taylor (1986):
    # Each row of the 24x24 DDM subleading matrix B = C_6(N_c)/[N_c^2(N_c^2-1)] - N_c^2 A_lead
    # has 5 nonzero entries (+24), whose Parke-Taylor row sum collapses by partial fractions to
    # Q(a,b,c,d) = -Z_a / (Z_c Z_d (Z_a - Z_c)(Z_a - Z_d)(Z_b - Z_d)). Grouping the 24 DDM
    # orderings into the 3 perfect matchings (1,k | i,j) of {1,2,3,4} yields:
    #   Delta_2 * (A_PT^dagger B A_PT) = 24 * [ |m2|^2 Re(tC1) + |m1|^2 Re(tC2)
    #                                         + Re(conj(m1)*m2 * (tC3 - tC2 - conj(tC1))) ],
    # with m1 = <12><34>, m2 = <13><24>, and per-matching bilinear form tC_k = 2*hC_k.
    def _ddm_matching_2hC(zk, nk, n1k, zi, ni, zj, nj, nij, sum_nij=None):
        s_ij = sum_nij if sum_nij is not None else g.add(ni, nj)
        q2_r = g.sub(s_ij, nij)
        q_i = g.sub(g.mul(zi[1], zj[0]), g.mul(zi[0], zj[1]))
        P2 = g.mul(n1k, q2_r)
        Q_raw = g.mul(zk[1], q_i)
        I_v = g.mul(g.sub(nk, g.c(1)), q_i)
        J2 = norm_val(g, g.scale(I_v, 2))
        U = g.neg(g.mul(zk[0], nij))
        V = g.mul(zk[1], g.sub(nj, ni))
        re = g.sub(g.add(g.mul(U, P2), g.scale(g.sq(Q_raw), 8)), g.mul(V, J2))
        im = g.add(g.mul(U, J2), g.mul(V, P2))
        return (re, im)

    tC1 = _ddm_matching_2hC(Z[2], A0, A1, Z[3], B0, Z[4], E1, B4)
    tC2 = _ddm_matching_2hC(Z[3], B0, B1, Z[2], A0, Z[4], E1, A4)
    tC3 = _ddm_matching_2hC(Z[4], E1, E0, Z[2], A0, Z[3], B0, RA, sum_nij=S0)

    m1_c = g.cmul(ang[(1, 2)], ang[(3, 4)])
    m2_c = g.cmul(ang[(1, 3)], ang[(2, 4)])
    mf3_c = g.cmul(g.conj(m1_c), m2_c)
    m1_n2 = g.mul(A1, B4)
    m2_n2 = g.mul(B1, A4)
    diff_tC = g.csub(g.csub(tC3, tC2), g.conj(tC1))
    sub_poly = g.add(
        g.add(g.mul(m2_n2, tC1[0]), g.mul(m1_n2, tC2[0])),
        g.sub(g.mul(mf3_c[0], diff_tC[0]), g.mul(mf3_c[1], diff_tC[1])),
    )
    sub_over_P4 = g.div(sub_poly, P4)
    psi_mhv_s = g.div(g.add(g.scale(num_div4, 3), g.scale(sub_over_P4, 4)), Delta2_div4)
    MHV6_scaled = g.mul(sum_s4, psi_mhv_s)

    # === STAGE 3a: Veronese-5 Helicity Tensor S_mat (407 ops) ===
    g.set_stage("3a1_setup")
    W234 = g.mul(W_pair[(2, 3)], W[4])
    u1_s = g.mul(W_pair[(1, 5)], W234)
    r_s = u1_s
    two_r_s = norm_val(g, g.add(r_s, r_s))
    lam_f1 = norm_val(g, g.scale(u1_s, 4))
    W1p1 = g.add(W[1], g.c(1))
    ang1_W1_4 = g.cscale(ang[(1, 4)], W[1])
    s3_cache = {}
    def s_triple(a, b, c):
        key = tuple(sorted((a, b, c)))
        if key not in s3_cache:
            x, y, z_ = key
            s3_cache[key] = g.add(g.add(s_m[(x, y)], s_m[(x, z_)]), s_m[(y, z_)])
        return s3_cache[key]
    s234 = s_triple(2, 3, 4)
    s234_2 = g.sq(s234)
    s234_8 = g.sq(g.sq(s234_2))
    two_W5 = norm_val(g, g.add(W[5], W[5]))
    two_W1 = norm_val(g, g.add(W[1], W[1]))

    M2_acc = [s234_8]
    MtN_acc, C04_i, TC13_r, TC13_i, C02_r, C02_i = [], [], [], [], [], []
    h2_r2_acc, h2_ih2_acc, tN_sum2_acc = [], [], []
    v_I_map, v_II_map, v_III_map = {}, {}, {}
    p3_conj_map, p3_angc_map, p3_x2_diff_map = {}, {}, {}
    wt_tc12_2, wt_tc12_3, wt_mdv_2, wt_mdv_3, wt_y3_2, wt_y3_3 = {}, {}, {}, {}, {}, {}
    dab2_map, dab3_map, dab1_map = {}, {}, {}
    two_W5_sm, two_W1_sm = {}, {}

    for (b_, c_, d_) in ((3, 4, 2), (4, 2, 3), (2, 3, 4)):
        g.set_stage("3a2_p_dab_v")
        sm_bc = s_m[(b_, c_)]; ang_bc = ang[(b_, c_)]
        p3_conj = (g.add(W[5], Z[d_][0]), Z[d_][1])
        p3_conj_map[d_] = p3_conj
        p3_r2 = g.sq(p3_conj[0]); p3_i2 = g.sq(p3_conj[1])
        p3_x2_diff_map[d_] = g.sub(p3_r2, p3_i2)

        if d_ in (2, 3):
            w5_sm = g.mul(two_W5, sm_bc); two_W5_sm[d_] = w5_sm
            w1_sm = g.mul(two_W1, sm_bc); two_W1_sm[d_] = w1_sm
            dab_3 = g.sub(g.mul(s234, s_triple(d_, 5, 0)), w5_sm)
            dab_1 = g.sub(w1_sm, g.mul(s234, s_triple(0, 1, d_)))
            if d_ == 2:
                t_d2 = g.sub(dab_1, s234_2)
                dab_2 = g.sub(t_d2, dab_3)
            else:
                u_d3 = g.add(dab_3, s234_2)
                dab_2 = g.sub(dab_1, u_d3)
            dab2_map[d_] = dab_2; dab3_map[d_] = dab_3; dab1_map[d_] = dab_1

            v_III, p3_angc = cmul_and_conj(g, p3_conj, ang_bc)
            v_I = (
                g.sub(g.mul(W1p1, v_III[0]), g.mul(s234, ang_bc[0])),
                g.sub(g.mul(W1p1, v_III[1]), g.mul(s234, ang_bc[1])),
            )
            v_II = g.csub(v_I, v_III)
            v_I_map[d_] = v_I; v_II_map[d_] = v_II; v_III_map[d_] = v_III
            p3_angc_map[d_] = p3_angc
        else:
            dab_1 = g.neg(g.add(t_d2, dab1_map[3]))
            dab_3 = g.neg(g.add(u_d3, dab3_map[2]))
            dab_2 = g.neg(g.add(g.add(dab2_map[2], dab2_map[3]), s234_2))

            v_II = g.cneg(g.cadd(v_II_map[2], v_II_map[3]))
            v_III = g.cneg(g.cadd(v_III_map[2], v_III_map[3]))
            v_I = g.cadd(v_II, v_III)
            p3ac_re = g.neg(g.add(p3_angc_map[2][0], p3_angc_map[3][0]))
            p3ac_im = g.sub(g.mul(p3_conj[1], ang_bc[0]), g.mul(p3_conj[0], ang_bc[1]))
            p3_angc_map[4] = (p3ac_re, p3ac_im)
            v_I_map[4] = v_I; v_II_map[4] = v_II; v_III_map[4] = v_III

        g.set_stage("3a3_v2_C04")
        v2r_, v2i_ = v_II[0], g.neg(v_II[1])
        v3r_, v3i_ = v_III[0], g.neg(v_III[1])
        v1r_, v1i_ = v_I[0], g.neg(v_I[1])
        v2r2 = g.sq(v2r_); v2i2 = g.sq(v2i_)
        v2_2r = g.sub(v2r2, v2i2); v2_2ih = g.mul(v2r_, v2i_); v2_n2 = g.add(v2r2, v2i2)
        v3r2 = g.sq(v3r_); v3i2 = g.sq(v3i_)
        v3_2r = g.sub(v3r2, v3i2); v3_2ih = g.mul(v3r_, v3i_); v3_n2 = g.add(v3r2, v3i2)
        v1r2 = g.sq(v1r_); v1i2 = g.sq(v1i_)
        v1_2r = g.sub(v1r2, v1i2); v1_2ih = g.mul(v1r_, v1i_); v1_n2 = g.add(v1r2, v1i2)
        h2_r = g.add(g.add(v2_2r, v3_2r), v1_2r)
        h2_ih = g.add(g.add(v2_2ih, v3_2ih), v1_2ih)
        h2_r2_acc.append(g.sq(h2_r))
        h2_ih2_acc.append(g.sq(h2_ih))
        C04_i.append(g.mul(h2_r, h2_ih))

        g.set_stage("3a4_scalar_v2_accum")
        tN_2 = g.mul(two_r_s, v2_n2)
        tN_3 = g.mul(two_r_s, v3_n2)
        tN_1 = g.mul(two_r_s, v1_n2)
        M_2 = g.add(g.sq(dab_2), tN_2); M_3 = g.add(g.sq(dab_3), tN_3); M_1 = g.add(g.sq(dab_1), tN_1)
        tN_sum = g.add(g.add(tN_2, tN_3), tN_1)
        TC13_r.append(g.mul(tN_sum, h2_r))
        TC13_i.append(g.mul(tN_sum, h2_ih))
        tN_sum2_acc.append(g.sq(tN_sum))
        for Mg, vng, v2rg, v2ihg in (
            (M_2, v2_n2, v2_2r, v2_2ih),
            (M_3, v3_n2, v3_2r, v3_2ih),
            (M_1, v1_n2, v1_2r, v1_2ih),
        ):
            M2_acc.append(g.sq(Mg))
            MtN_acc.append(g.mul(Mg, vng))
            C02_r.append(g.mul(Mg, v2rg)); C02_i.append(g.mul(Mg, v2ihg))

        g.set_stage("3a5_v1_weights")
        td1 = g.mul(tN_1, dab_1); wt_tc12_2[d_] = g.add(g.mul(tN_2, dab_2), td1); wt_tc12_3[d_] = g.add(g.mul(tN_3, dab_3), td1)
        md1 = g.mul(M_1, dab_1); wt_mdv_2[d_] = g.add(g.mul(M_2, dab_2), md1); wt_mdv_3[d_] = g.add(g.mul(M_3, dab_3), md1)
        yv1 = g.mul(dab_1, v1_2r); wt_y3_2[d_] = g.add(g.mul(dab_2, v2_2r), yv1); wt_y3_3[d_] = g.add(g.mul(dab_3, v3_2r), yv1)

    g.set_stage("3a6_assemble_S")
    M2s = g.sum_list(M2_acc); A1_over_rs = g.sum_list(MtN_acc)
    r_s2 = g.sq(r_s)
    four_r_s2 = g.sq(two_r_s)
    S_r2 = g.sum_list(h2_r2_acc)
    S_ih2 = g.sum_list(h2_ih2_acc)
    a_h2 = g.mul(r_s2, S_r2)
    b_h2 = g.mul(four_r_s2, S_ih2)
    b04r = g.sub(a_h2, b_h2)
    h2_n2_rs2 = g.add(a_h2, b_h2)
    b04i = g.mul(four_r_s2, g.sum_list(C04_i))
    tN2s_3 = g.add(g.sum_list(tN_sum2_acc), norm_val(g, g.scale(h2_n2_rs2, 2)))
    tN2s = norm_val(g, g.scale(tN2s_3, Fraction(1, 3)))
    half_tN2s = norm_val(g, g.scale(tN2s_3, Fraction(1, 6)))
    A0 = g.sub(M2s, half_tN2s)
    tc13r = norm_val(g, g.scale(g.sum_list(TC13_r), Fraction(1, 2)))
    tc13i = g.sum_list(TC13_i)
    c02r = g.sum_list(C02_r); c02i_h = g.sum_list(C02_i)
    def sum_v23(w2_map, w3_map):
        a2 = g.sub(w2_map[2], w2_map[4]); a3 = g.sub(w2_map[3], w2_map[4])
        b2 = g.sub(w3_map[2], w3_map[4]); b3 = g.sub(w3_map[3], w3_map[4])
        re = g.sum_list([
            g.mul(a2, v_II_map[2][0]), g.mul(a3, v_II_map[3][0]),
            g.mul(b2, v_III_map[2][0]), g.mul(b3, v_III_map[3][0]),
        ])
        im = g.neg(g.sum_list([
            g.mul(a2, v_II_map[2][1]), g.mul(a3, v_II_map[3][1]),
            g.mul(b2, v_III_map[2][1]), g.mul(b3, v_III_map[3][1]),
        ]))
        return re, im
    tc12r, tc12i = sum_v23(wt_tc12_2, wt_tc12_3)
    mdvr, mdvi = sum_v23(wt_mdv_2, wt_mdv_3)
    y3r, y3i = sum_v23(wt_y3_2, wt_y3_3)
    ry3r = norm_val(g, g.mul(two_r_s, y3r)); ry3i = norm_val(g, g.mul(two_r_s, y3i))
    S_mat = [[None] * 5 for _ in range(5)]
    S_mat[0][0] = g.add(A0, b04r); S_mat[1][1] = g.sub(A0, b04r); S_mat[0][1] = S_mat[1][0] = g.neg(b04i)
    S_mat[2][2] = g.sub(A1_over_rs, tc13r); S_mat[3][3] = g.add(A1_over_rs, tc13r); S_mat[2][3] = S_mat[3][2] = tc13i
    S_mat[0][2] = S_mat[2][0] = g.sub(g.add(mdvr, tc12r), ry3r)
    S_mat[1][3] = S_mat[3][1] = g.add(mdvr, ry3r)
    S_mat[0][3] = S_mat[3][0] = g.add(g.add(mdvi, tc12i), ry3i)
    S_mat[1][2] = S_mat[2][1] = g.sub(ry3i, mdvi)
    S_mat[4][4] = tN2s
    S_mat[2][4] = S_mat[4][2] = tc12r; S_mat[3][4] = S_mat[4][3] = g.neg(tc12i)
    S_mat[0][4] = S_mat[4][0] = g.mul(two_r_s, c02r); S_mat[1][4] = S_mat[4][1] = g.neg(g.mul(lam_f1, c02i_h))

    # === STAGE 3c: KLT 4 -> 6 (87 ops) ===
    g.set_stage("3c_KLT")
    perms3 = list(itertools.permutations([2, 3, 4]))
    u43 = g.cmul(wZ_conj[4], Z[3])
    u42 = g.cmul(wZ_conj[4], Z[2])
    s04_W5 = g.add(s_m[(0, 4)], W[5])  # shared with s_triple(0, 4, 5)
    r34 = g.div(W[3], W[4])
    wZ_ang_34 = (g.sub(g.mul(r34, u43[0]), s_m[(0, 3)]), g.neg(g.mul(r34, u43[1])))
    m0c_map = {
        (3, 4): (g.sub(u43[0], s04_W5), g.neg(u43[1])),
        (2, 4): (g.sub(u42[0], s04_W5), g.neg(u42[1])),
        (4, 3): (g.sub(wZ_ang_34[0], W[5]), g.neg(wZ_ang_34[1])),
        (4, 2): (g.neg(g.add(ang1_W1_4[0], wZ_ang_34[0])), g.add(ang1_W1_4[1], wZ_ang_34[1])),
    }
    t_klt = [
        g.cneg(g.conj(m0c_map[(3, 4)])),
        g.cneg(g.conj(m0c_map[(4, 3)])),
        g.cneg(g.conj(m0c_map[(2, 4)])),
        g.cneg(g.conj(m0c_map[(4, 2)])),
    ]
    w_klt = [None] * 6
    for j in range(4):
        w_klt[j] = g.cmul(ang[(1, perms3[j][0])], t_klt[j])
    w13 = g.cadd(w_klt[1], w_klt[3])
    w_klt[4] = g.cadd(g.csub(w13, w_klt[2]), v_II_map[3])
    w_klt[5] = g.csub(g.csub(w13, w_klt[0]), v_II_map[2])
    a00, a01, a10, a11 = w_klt[4][0], w_klt[5][0], w_klt[4][1], w_klt[5][1]
    dk = g.sub(g.mul(a00, a11), g.mul(a01, a10))
    b00, b01, b10, b11 = g.div(a11, dk), g.div(a01, dk), g.div(a10, dk), g.div(a00, dk)
    row4 = [g.sub(g.mul(b01, w_klt[j][1]), g.mul(b00, w_klt[j][0])) for j in range(4)]
    row5 = [g.sub(g.mul(b10, w_klt[j][0]), g.mul(b11, w_klt[j][1])) for j in range(4)]

    # === STAGE 3b: F_b4 (65 + 126 = 191 ops) ===
    b4_ords = [(0, 1, 2, 3, 4, 5), (0, 1, 2, 4, 3, 5), (0, 1, 3, 2, 4, 5), (0, 1, 3, 4, 2, 5)]
    eps_perm = (+1, -1, -1, +1)

    g.set_stage("3b1_S3")
    W1p1_sq = g.sq(W1p1)
    Q0_s, Q1_s, Q2_s = {}, {}, {}
    for x2, d_, e_ in ((2, 3, 4), (3, 4, 2)):
        s01 = s_triple(0, 1, x2)
        w5_x2 = W_pair[(5, x2)]
        ax, ay = ang[(1, x2)]
        u = norm_val(g, g.scale(g.div(ax, ang_n2[(1, x2)]), 2))
        t1 = g.add(u, W1p1)
        t2 = g.add(t1, W1p1)
        Uq_num_r = g.sub(g.mul(t1, ax), g.c(1))
        Uq_num_i = g.neg(g.mul(t1, ay))
        q1_num_r = g.add(g.sub(g.mul(t2, ax), g.c(1)), g.mul(W1p1_sq, ang_n2[(1, x2)]))
        q1_num_i = g.neg(g.mul(t2, ay))
        Q1_s[x2] = g.cscale((q1_num_r, q1_num_i), g.neg(g.div(w5_x2, s01)))
        dV1 = norm_val(g, g.scale(two_W1_sm[x2], 2))
        V1 = (g.neg(g.div(v_I_map[x2][0], dV1)), g.neg(g.div(v_I_map[x2][1], dV1)))
        Q0_s[x2] = g.cmul(Q1_s[x2], V1)
        Uq = (g.div(Uq_num_r, s01), g.div(Uq_num_i, s01))
        Q2_s[x2] = g.cmul(Uq, g.conj(ang[(d_, e_)]))

    g.set_stage("3b2_S2_and_F")
    sa50 = {a: s_triple(a, 5, 0) for a in (2, 3, 4)}
    P0_s, P1_s, P2_s = {}, {}, {}
    for x4, (a_, b_) in ((4, (2, 3)), (3, (2, 4)), (2, (3, 4))):
        w1_x4 = W_pair[(1, x4)]
        if x4 in (2, 3):
            dV3 = norm_val(g, g.scale(two_W5_sm[x4], 2))
        else:
            dV3 = norm_val(g, g.scale(g.mul(two_W5, s_m[(2, 3)]), 2))
        V3 = (g.div(v_III_map[x4][0], dV3), g.div(v_III_map[x4][1], dV3))
        p3c2 = (p3_x2_diff_map[x4], norm_val(g, g.scale(g.mul(p3_conj_map[x4][0], p3_conj_map[x4][1]), 2)))
        P1_s[x4] = g.cscale(p3c2, g.div(w1_x4, sa50[x4]))
        P0_s[x4] = g.cmul(P1_s[x4], V3)
        P2_s[x4] = (g.div(p3_angc_map[x4][0], sa50[x4]), g.div(p3_angc_map[x4][1], sa50[x4]))

    F_b4 = []
    c_row = []
    for idx_o, o in enumerate(b4_ords):
        x0, x1, x2, x3, x4, x5 = o
        ep = eps_perm[idx_o]
        wk = w_klt[idx_o]
        g0 = g.cadd(P0_s[x4], Q0_s[x2])
        g1 = g.cadd(P1_s[x4], Q1_s[x2])
        g2 = g.cadd(P2_s[x4], Q2_s[x2])
        ti = g.div(wk[1], wk[0])
        denom = g.add(wk[0], g.mul(wk[1], ti))
        ci = g.neg(denom) if ep > 0 else denom
        f0 = (g.sub(g0[0], g.mul(ti, g0[1])), g.add(g0[1], g.mul(ti, g0[0])))
        f1 = (g.sub(g1[0], g.mul(ti, g1[1])), g.add(g1[1], g.mul(ti, g1[0])))
        f2 = g.sub(g2[0], g.mul(ti, g2[1]))
        F_b4.append([f0[0], f0[1], f1[0], f1[1], f2])
        c_row.append(ci)

    # === STAGE 3d: LU(F) + Direct M = U_F S U_F^T + div-LDL^T(M) + KLT Lift (258 ops) ===
    g.set_stage("3d1_LU_F")
    W_mat = [list(row) for row in F_b4]
    L_F = [[g.c(0) for _ in range(4)] for _ in range(4)]
    U_F = [[g.c(1 if r == c else 0) for c in range(5)] for r in range(4)]
    for j in range(4):
        piv = W_mat[j][j]
        L_F[j][j] = piv
        for c in range(j + 1, 5):
            U_F[j][c] = g.div(W_mat[j][c], piv)
        for i in range(j + 1, 4):
            lij = W_mat[i][j]
            L_F[i][j] = lij
            for c in range(j + 1, 5):
                W_mat[i][c] = g.sub(W_mat[i][c], g.mul(lij, U_F[j][c]))
    for r in range(4):
        U_F[r][4] = norm_val(g, g.scale(U_F[r][4], Fraction(3, 4)))
    for i in range(4):
        for j in range(i + 1):
            L_F[i][j] = g.div(L_F[i][j], c_row[i])

    g.set_stage("3d3_H_and_M")
    Y = [[None] * 5 for _ in range(4)]
    for a in range(4):
        for k in range(a + 1, 5):
            Y[a][k] = g.sum_list([S_mat[a][k]] + [g.mul(U_F[a][l], S_mat[l][k]) for l in range(a + 1, 5)])
    M = [[None] * 4 for _ in range(4)]
    for a in range(4):
        M[a][a] = g.sum_list([S_mat[a][a]] + [g.mul(U_F[a][k], g.add(Y[a][k], S_mat[a][k])) for k in range(a + 1, 5)])
        for b in range(a + 1, 4):
            M[a][b] = M[b][a] = g.sum_list([Y[a][b]] + [g.mul(Y[a][k], U_F[b][k]) for k in range(b + 1, 5)])

    g.set_stage("3d4_LDLT_M_L4")
    L_M, D_M = _ldlt_fast_div(g, M, 4)
    D4 = [g.mul(g.sq(L_F[j][j]), D_M[j]) for j in range(4)]
    L4 = [[g.c(1 if r == c else 0) for c in range(4)] for r in range(4)]
    for j in range(4):
        for i in range(j + 1, 4):
            terms = (
                [L_F[i][j]]
                + [g.mul(L_F[i][k], L_M[k][j]) for k in range(j + 1, i)]
                + [g.mul(L_F[i][i], L_M[i][j])]
            )
            L4[i][j] = g.div(g.sum_list(terms), L_F[j][j])

    g.set_stage("3d5_row45")
    v6_list = []
    for k in range(4):
        col4 = [L4[r][k] for r in range(4)]
        v4_entry = g.sum_list([g.mul(row4[j], col4[j]) for j in range(k, 4)])
        v5_entry = g.sum_list([g.mul(row5[j], col4[j]) for j in range(k, 4)])
        v6_list.append(col4 + [v4_entry, v5_entry])

    # === STAGE 3e: BCJ 6 -> 24 (57 + 73 + 117 + 102 = 349 ops) ===
    g.set_stage("3e1_setup")
    bcj_ords = [(0, 1) + perm + (5,) for perm in perms3]
    c1_a5 = {a: g.div(W[5], ang_n2[(0, a)]) for a in (2, 3, 4)}
    t_ab = {(a, b): g.div(s_m[(a, b)], s_m[(0, a)]) for a in (2, 3, 4) for b in (2, 3, 4) if a != b}
    c1_ab, c1_a = {}, {}
    for a in (2, 3, 4):
        b1, b2 = [x for x in (2, 3, 4) if x != a]
        c1_ab[(a, b1)] = g.add(c1_a5[a], t_ab[(a, b2)])
        c1_ab[(a, b2)] = g.add(c1_a5[a], t_ab[(a, b1)])
        c1_a[a] = g.add(c1_ab[(a, b1)], t_ab[(a, b1)])
    step2_inv = {}
    for c in (2, 3, 4):
        a, b = [x for x in (2, 3, 4) if x != c]
        s0ab = g.add(g.add(s_m[(0, a)], s_m[(0, b)]), s_m[(a, b)])
        ta = g.neg(g.div(s_m[(a, 5)], s0ab))
        tb = g.neg(g.div(s_m[(b, 5)], s0ab))
        m00 = g.div(ta, t_ab[(b, a)])
        m11 = g.div(tb, t_ab[(a, b)])
        m10 = g.add(m00, ta)
        m01 = g.add(m11, tb)
        u_ab = g.neg(g.div(c1_ab[(a, b)], c1_a5[a]))
        u_ba = g.neg(g.div(c1_ab[(b, a)], c1_a5[b]))
        step2_inv[c] = (a, b, u_ab, u_ba, m00, m01, m10, m11)
    c3_0 = g.inv(W[5])
    s12_15 = g.div(s_m[(1, 2)], s_m[(1, 5)])
    s13_15 = g.div(s_m[(1, 3)], s_m[(1, 5)])
    c3_a = {2: g.add(c3_0, s12_15), 3: g.add(c3_0, s13_15)}
    c3_c = {2: g.neg(g.add(g.c(1), s12_15)), 3: g.neg(g.add(g.c(1), s13_15))}
    c3_c[4] = g.add(c3_a[2], s13_15)
    c3_a[4] = g.sub(c3_c[2], s13_15)

    x24_list = []
    for k, v6 in enumerate(v6_list):
        A = {o: val for o, val in zip(bcj_ords, v6)}
        g.set_stage("3e2_step1")
        for a, b, c in perms3:
            A[(0, a, 1, b, c, 5)] = g.add(
                g.add(g.mul(c1_a[a], A[(0, 1, a, b, c, 5)]), g.mul(c1_ab[(a, b)], A[(0, 1, b, a, c, 5)])),
                g.mul(c1_a5[a], A[(0, 1, b, c, a, 5)]),
            )
        g.set_stage("3e3_step2")
        for c in (2, 3, 4):
            a, b, u_ab, u_ba, m00, m01, m10, m11 = step2_inv[c]
            r1 = g.sub(A[(0, b, 1, c, a, 5)], g.mul(u_ab, A[(0, b, 1, a, c, 5)]))
            r2 = g.sub(A[(0, a, 1, c, b, 5)], g.mul(u_ba, A[(0, a, 1, b, c, 5)]))
            A[(0, a, b, 1, c, 5)] = g.sub(g.mul(m00, r1), g.mul(m01, r2))
            A[(0, b, a, 1, c, 5)] = g.sub(g.mul(m11, r2), g.mul(m10, r1))
        g.set_stage("3e4_step3")
        for a, b, c in perms3:
            A[(0, a, b, c, 1, 5)] = g.add(
                g.add(g.mul(c3_0, A[(0, 1, a, b, c, 5)]), g.mul(c3_a[a], A[(0, a, 1, b, c, 5)])),
                g.mul(c3_c[c], A[(0, a, b, 1, c, 5)]),
            )
        x24_list.append([A[o] for o in orders])

    # === STAGE 3f: 8-Bucket S_4 WHT Colour Sum & Final Assembly (526 + 71 = 597 ops) ===
    g.set_stage("3f1_C6_quads")
    weights_8 = [
        Fraction(27, 5), Fraction(-66, 5), Fraction(48, 5),
        Fraction(9), Fraction(6), Fraction(9, 5), Fraction(18), Fraction(-12),
    ]
    buckets_per_k = [_eval_C6_quad_opt3(g, x24_list[k], ord_idx) for k in range(4)]
    g.set_stage("3f2_weights_final")
    qk = [g.sum_list([g.scale(buckets_per_k[k][bi], weights_8[bi]) for bi in range(8)]) for k in range(4)]
    tr_MG = g.sum_list([g.mul(D4[k], qk[k]) for k in range(4)])
    denom_sq = g.sq(g.mul(u1_s, te1_n2))
    total_pre = g.div(
        g.add(g.scale(MHV6_scaled, 864), g.scale(g.div(g.mul(tr_MG, four_r_s2), s234_8), 720)),
        denom_sq,
    )
    return g.dump(total_pre)


if __name__ == "__main__":
    code, n_ops, stages = build_n6()
    print(f"n6.slp: {n_ops} ops")
    for k, v in stages.items():
        print(f"  {k:22s}: {v:5d} ops")
