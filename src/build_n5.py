"""Exact 83-operation straight-line program generator for S_5 (gg -> ggg) in SU(3) QCD.

Mathematical derivation:
  All non-vanishing five-gluon tree helicity amplitudes are MHV or MHV-bar, so
    S_5 = 2 * (N_c^2 - 1) N_c^3 * (sum_{1<=i<j<=5} s_{ij}^4) * (1/2) * sum_{cyc in S_4/Z_2} 1 / prod(s_edge)
  with (N_c^2 - 1) N_c^3 = 8 * 27 = 216 (and the exact Parke-Taylor / DDM colour-sum normalisation
  yielding an overall rational constant of 1728 in dot-product coordinates d_{ij} = p_i . p_j = s_{ij}/2).

  In K_4 matching coordinates on the 5 independent dot products (d01, d23, d02, d13, d03):
    x = d01 + d23, u = d23 - d01, y = d02 + d13, v = d13 - d02,
    z = -(x + y), d12 = z - d03, w = d12 - d03,
    A = d01*d23, B = d02*d13, C = d03*d12,
    S1 = A + B + C, tD = C - A - B,
    m1 = x*y - tD, tW_half = m1 - tD,
    P4_4 = tW_half^2 - (u*v)^2  (= 4 * prod_{j=1..4} d_{j5}),
    Delta = tD^2 - 4*A*B,
    -R/2 = tW_half - w^2  (exact identity: tW_half - w^2 = -(u^2 + v^2 + w^2)/2),
    -H/2 = -R/2 - (1/2)*S1,
    N4 = 4*(-H/2)^2 - 3*Delta  (= (1/4) * sum_{1<=i<j<=5} d_{ij}^4),
    num_cyc = S1*(z*m1 - u*v*w) + 2*z*A*B + (2*C + S1)*(B*x + A*y),
    S_5 = 1728 * N4 * num_cyc / (P4_4 * A * B * C).

  Stage breakdown (83 real operations total, formal degree bound 20):
    dots: 35 | setup: 7 | match: 3 | shared: 6 | P4: 6 | N4: 9 | num_cyc: 12 | final: 5.
"""
from __future__ import annotations

from slp2 import SLP2, Val, input_names


def _mdot(s: SLP2, i: int, j: int) -> Val:
    p = lambda k, mu: s.inp(f"p{k}_{mu}")
    t0 = s.mul(p(i, 0), p(j, 0))
    t1 = s.mul(p(i, 1), p(j, 1))
    t2 = s.mul(p(i, 2), p(j, 2))
    t3 = s.mul(p(i, 3), p(j, 3))
    return s.sub(s.sub(t0, t1), s.add(t2, t3))


def build_n5() -> tuple[str, int, dict[str, int]]:
    s = SLP2(input_names(5))

    s.set_stage("dots")
    d01 = _mdot(s, 1, 2)
    d23 = _mdot(s, 3, 4)
    d02 = _mdot(s, 1, 3)
    d13 = _mdot(s, 2, 4)
    d03 = _mdot(s, 1, 4)

    s.set_stage("setup")
    x = s.add(d01, d23)
    u = s.sub(d23, d01)
    y = s.add(d02, d13)
    v = s.sub(d13, d02)
    z = s.neg(s.add(x, y))
    d12 = s.sub(z, d03)
    w = s.sub(d12, d03)

    s.set_stage("match")
    A = s.mul(d01, d23)
    B = s.mul(d02, d13)
    C = s.mul(d03, d12)

    s.set_stage("shared")
    ab_sum = s.add(A, B)
    S1 = s.add(C, ab_sum)
    tD = s.sub(C, ab_sum)
    AB = s.mul(A, B)
    xy = s.mul(x, y)
    half_S1 = Val(s._emit("mul", S1.node, "1/2"), S1.scale)

    s.set_stage("P4")
    m1 = s.sub(xy, tD)
    tW_half = s.sub(m1, tD)
    uv = s.mul(u, v)
    P4_4 = s.sub(s.sq(tW_half), s.sq(uv))

    s.set_stage("N4")
    Delta = s.sub(s.sq(tD), s.scale(AB, 4))
    R_half_neg = s.sub(tW_half, s.sq(w))
    H_half_neg = s.sub(R_half_neg, half_S1)
    N4 = s.sub(s.scale(s.sq(H_half_neg), 4), s.scale(Delta, 3))

    s.set_stage("num_cyc")
    z_m1 = s.mul(z, m1)
    uvw = s.mul(uv, w)
    diff = s.sub(z_m1, uvw)
    term0 = s.scale(s.mul(half_S1, diff), 2)
    zAB = s.scale(s.mul(z, AB), 2)
    BxAy = s.add(s.mul(B, x), s.mul(A, y))
    sC = s.scale(s.add(C, half_S1), 2)
    term2 = s.mul(sC, BxAy)
    num_cyc = s.add(s.add(term0, zAB), term2)

    s.set_stage("final")
    ABC = s.mul(C, AB)
    denom = s.mul(P4_4, ABC)
    res = s.scale(s.div(s.mul(N4, num_cyc), denom), 1728)
    return s.dump(res)


if __name__ == "__main__":
    code, n_ops, stages = build_n5()
    print(f"n5.slp: {n_ops} ops | stages = {stages}")
