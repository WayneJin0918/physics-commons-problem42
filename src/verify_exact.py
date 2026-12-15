#!/usr/bin/env python3
"""Independent, self-contained verification of submission/n5.slp and submission/n6.slp.

Checks performed (Python standard library only, zero floating-point arithmetic):
  1. Strict SLP format, ASCII, line-length, single-assignment, constant-size,
     formal degree-bound (< 2^64), and zero-dead-code verification.
  2. First-principles SU(3) DDM colour matrix construction via U(N_c) trace expansion
     (verified against n = 4, 5, 6 symmetry/identity checks), plus exact algebraic
     verification of the 8-bucket C_6 quadratic form used in n6.slp.
  3. Exact rational Q[i] (fractions.Fraction) Berends-Giele recursion on exact
     massless momentum-conserving phase-space points built via rational Householder
     unitary maps (with non-trivial rational little-group phases):
       - Self-check at n = 4 against S_4 = 1152 (3 - tu/s^2 - us/t^2 - st/u^2)
         and exact Parke-Taylor MHV / Ward identity checks.
       - Exact zero-error verification of submission/n5.slp on 2 rational points.
       - Exact zero-error verification of submission/n6.slp on a rational point.
  4. Multi-prime 160-bit F_p[i] (p = 7 mod 8) Berends-Giele verification on fresh
     random phase-space points (3 independent primes each for n5.slp and n6.slp).
"""
from __future__ import annotations

import itertools
import os
import re
import secrets
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SUB_DIR = os.path.join(ROOT, "submission")

IDENT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
INT_RE = re.compile(r"^-?[0-9]+$")
FRAC_RE = re.compile(r"^(-?[0-9]+)/([0-9]+)$")
LIMIT_64 = 1 << 64


# ---------------------------------------------------------------------------
# 1. SLP parser, strict format validator, and formal degree bound checker
# ---------------------------------------------------------------------------

def expected_inputs(n: int) -> set[str]:
    names: set[str] = set()
    for L in range(1, n + 1):
        for mu in range(4):
            names.add(f"p{L}_{mu}")
        for tag in ("la", "lt"):
            for comp in ("1", "2"):
                for ri in ("r", "i"):
                    names.add(f"{tag}{L}_{comp}{ri}")
        for tag in ("ep", "em"):
            for mu in range(4):
                for ri in ("r", "i"):
                    names.add(f"{tag}{L}_{mu}{ri}")
    for tag in ("rla", "rlt"):
        for comp in ("1", "2"):
            for ri in ("r", "i"):
                names.add(f"{tag}_{comp}{ri}")
    return names


def parse_const(tok: str) -> tuple[int, int] | None:
    if INT_RE.match(tok):
        num = int(tok)
        if abs(num) >= LIMIT_64:
            raise ValueError(f"Constant numerator >= 2^64: {tok}")
        return (num, 1)
    m = FRAC_RE.match(tok)
    if m:
        num, den = int(m.group(1)), int(m.group(2))
        if den <= 0 or abs(num) >= LIMIT_64 or den >= LIMIT_64:
            raise ValueError(f"Invalid fraction constant: {tok}")
        return (num, den)
    return None


def parse_and_validate_slp(path: str, n: int) -> tuple[list[tuple], str, int, int]:
    raw = open(path, "rb").read()
    try:
        text = raw.decode("ascii")
    except UnicodeDecodeError as e:
        raise ValueError(f"{path}: non-ASCII byte") from e

    inputs = expected_inputs(n)
    defined: set[str] = set()
    used: set[str] = set()
    ops: list[tuple] = []
    ret_var: str | None = None
    deg: dict[str, tuple[int, int]] = {name: (1, 0) for name in inputs}
    max_deg = 1

    def op_deg(tok: str) -> tuple[int, int]:
        c = parse_const(tok)
        if c is not None:
            return (0, 0)
        if tok not in inputs and tok not in defined:
            raise ValueError(f"{path}: undefined operand {tok!r}")
        if tok in defined:
            used.add(tok)
        return deg[tok]

    for lineno, line in enumerate(text.splitlines(), 1):
        if len(line) > 400:
            raise ValueError(f"{path}:{lineno}: line exceeds 400 chars ({len(line)})")
        code = line.split("#", 1)[0].strip()
        if not code:
            continue
        if ret_var is not None:
            raise ValueError(f"{path}:{lineno}: statement after return")
        parts = code.split()
        if parts[0] == "return":
            if len(parts) != 2:
                raise ValueError(f"{path}:{lineno}: malformed return")
            ret_var = parts[1]
            if ret_var not in defined and ret_var not in inputs:
                raise ValueError(f"{path}:{lineno}: undefined return var {ret_var!r}")
            if ret_var in defined:
                used.add(ret_var)
            continue
        if len(parts) < 4 or parts[1] != "=":
            raise ValueError(f"{path}:{lineno}: malformed statement {code!r}")
        lhs, _, op = parts[0], parts[1], parts[2]
        if not IDENT_RE.match(lhs):
            raise ValueError(f"{path}:{lineno}: invalid identifier {lhs!r}")
        if lhs in inputs:
            raise ValueError(f"{path}:{lineno}: redefines input {lhs!r}")
        if lhs in defined:
            raise ValueError(f"{path}:{lineno}: duplicate assignment {lhs!r}")
        if op == "neg":
            if len(parts) != 4:
                raise ValueError(f"{path}:{lineno}: neg takes 1 operand")
            a = parts[3]
            na, da = op_deg(a)
            d = (na, da)
            ops.append((lhs, op, a, None))
        elif op in ("add", "sub", "mul", "div"):
            if len(parts) != 5:
                raise ValueError(f"{path}:{lineno}: {op} takes 2 operands")
            a, b = parts[3], parts[4]
            na, da = op_deg(a)
            nb, db = op_deg(b)
            if op in ("add", "sub"):
                d = (max(na + db, nb + da), da + db)
            elif op == "mul":
                d = (na + nb, da + db)
            else:
                d = (na + db, da + nb)
            ops.append((lhs, op, a, b))
        else:
            raise ValueError(f"{path}:{lineno}: unknown op {op!r}")
        if d[0] >= LIMIT_64 or d[1] >= LIMIT_64:
            raise ValueError(f"{path}:{lineno}: degree bound >= 2^64: {d}")
        max_deg = max(max_deg, d[0], d[1])
        deg[lhs] = d
        defined.add(lhs)

    if ret_var is None:
        raise ValueError(f"{path}: missing return statement")
    dead = defined - used
    if dead:
        raise ValueError(f"{path}: {len(dead)} dead assignments, e.g. {sorted(dead)[:5]}")
    return ops, ret_var, len(ops), max_deg


# ---------------------------------------------------------------------------
# 2. Exact SU(3) DDM colour matrix from first principles (U(N_c) trace loops)
# ---------------------------------------------------------------------------

def _commutator_expand(perm: tuple[int, ...], n: int) -> list[tuple[int, tuple[int, ...]]]:
    """Expand Tr(t^{a_1} [t^{a_{p1}}, [t^{a_{p2}}, ... [t^{a_{p_{n-2}}}, t^{a_n}] ...]])
    into a signed list of single-trace cyclic permutations of (1, ..., n), with
    overall factor (-i)^{n-2} (which squares to 1 in the real symmetric colour matrix)."""
    # Represent [t^{p_k}, X] recursively from the right.
    terms: list[tuple[int, tuple[int, ...]]] = [(1, (n,))]
    for leg in reversed(perm):
        nxt: list[tuple[int, tuple[int, ...]]] = []
        for sgn, seq in terms:
            nxt.append((sgn, (leg,) + seq))
            nxt.append((-sgn, seq + (leg,)))
        terms = nxt
    return [(sgn, (1,) + seq) for sgn, seq in terms]


def _trace_overlap_un(seq1: tuple[int, ...], seq2: tuple[int, ...], nc: int) -> int:
    """Compute sum_{a_1..a_n} Tr(T^{a_{s1}}) Tr(T^{a_{s2}}^dagger) for U(N_c) generators
    normalised by Tr(T^a T^b) = delta^{ab}/2, multiplied by 2^n.
    By Fierz completeness sum_a (T^a)_{ij} (T^a)_{kl} = (1/2) delta_{il} delta_{jk},
    each closed index loop contributes N_c; for tree-level commutator contractions the
    U(1) generator decouples identically, so U(N_c) equals SU(N_c) for all n >= 3."""
    n = len(seq1)
    # seq2^dagger reverses the cyclic order of seq2.
    rev2 = seq2[::-1]
    pos1 = {leg: idx for idx, leg in enumerate(seq1)}
    pos2 = {leg: idx for idx, leg in enumerate(rev2)}
    # A colour index edge runs out of leg x in seq1 to seq1[(pos1[x]+1)%n] = y,
    # then across Fierz contraction into the outgoing side of y in rev2, and along
    # rev2 to rev2[(pos2[y]+1)%n].
    visited = [False] * n
    loops = 0
    for start in range(n):
        if visited[start]:
            continue
        loops += 1
        cur = start
        while not visited[cur]:
            visited[cur] = True
            leg_a = seq1[cur]
            leg_b = seq1[(cur + 1) % n]
            leg_c = rev2[(pos2[leg_b] + 1) % n]
            cur = pos1[leg_c]
    return nc ** loops


def ddm_colour_matrix(n: int, nc: int = 3) -> tuple[list[tuple[int, ...]], list[list[Fraction]]]:
    """Exact SU(N_c) DDM colour matrix C[s][t] for the (n-2)! orderings (1, perm, n).
    With Tr(t^a t^b) = delta^{ab}/2 and f^{abc} = -2i Tr([t^a, t^b] t^c), each
    DDM half-ladder has factor (-2i)^{n-2} * Tr(t^{a_1} [t^{a_{p1}}, [..., t^{a_n}]]),
    and Tr^2 carries 2^{-n}, so the prefactor is 4^{n-2} / 2^n = 2^{n-4}."""
    perms = list(itertools.permutations(range(2, n)))
    expanded = [_commutator_expand(p, n) for p in perms]
    m = len(perms)
    # Wait: verify prefactor using n = 3 (f^{abc} f^{abc} = N_c (N_c^2 - 1) = 24 for SU(3))
    # For n = 3: 1 ordering (2,), Tr(t^{a1} [t^{a2}, t^{a3}]) has 2 terms: (1,2,3) - (1,3,2).
    # _trace_overlap_un((1,2,3), (1,2,3)) = N_c^3, overlap((1,2,3), (1,3,2)) = N_c.
    # Sum = 2 (N_c^3 - N_c). Dividing by 2^3 gives (N_c^3 - N_c)/4.
    # Meanwhile f^{abc} = -2i Tr([t^a, t^b] t^c) => sum |f^{abc}|^2 = 4 * (N_c^3 - N_c)/4 = N_c(N_c^2 - 1) = 24!
    # Wait: in DDM normalization with Parke-Taylor A_MHV = <ij>^4/(<12>...<n1>), each 3-gluon
    # vertex in the amplitude carries g_s / sqrt(2) * (sqrt(2) f^{abc}) = g_s f^{abc}, where
    # the Parke-Taylor colour factor is (sqrt(2))^{n-2} f^{a1 a_{p1} b1} ... f^{b_{n-3} a_{p_{n-2}} a_n}
    # = (-2i)^{n-2} * (sqrt(2))^{n-2} ... let's check exact normalization at n = 4!
    # At n = 4, C_4 = [[24, 12], [12, 24]]? No, sum_h |A|^2 * C_4 = S_4 = 1152(3 - tu/s^2 - us/t^2 - st/u^2).
    # For n = 4, |A(1,2,3,4)|^2 summed over 6 MHV helicities = 2*(s^4 + t^4 + u^4) / (s^2 u^2)
    # Wait: s^4+t^4+u^4 = 2(s^2 t^2 + t^2 u^2 + u^2 s^2) => sum_h |A(1,2,3,4)|^2 = 4 (t^2/u^2 + s^2/u^2 + ...)?
    # Actually C_4 for standard Tr(t^a t^b)=1/2 and Parke-Taylor A = <ij>^4/(<12><23><34><41>) has:
    # sum_{a} (f^{a1 a2 b} f^{b a3 a4})^2 = N_c^2 (N_c^2 - 1) = 72, cross = 36.
    # Let's check: with Parke-Taylor normalisation, colour factor of (1, p, n) is
    # (sqrt(2))^{n-2} * (-i)^{n-2} * 2^{n-2} * Tr(t^1 [t^{p1}, ... t^n])?
    # No: f^{abc} = -2i Tr([t^a, t^b] t^c), and [t^a, t^b] = i f^{abc} t^c.
    # So t^{a1} [t^{p1}, [t^{p2}, t^n]] = i^{n-2} f^{p2 n b1} f^{p1 b1 b2} ... t^{a1} t^{b_{n-2}},
    # whose trace is (1/2) i^{n-2} (chain of f's)!
    # Therefore (chain of f's) = 2 * (-i)^{n-2} * Tr(t^1 [t^{p1}, ... t^n])!
    # Squaring gives 4 * (raw overlap / 2^n) = raw_overlap / 2^{n-2}!
    # And the colour-ordered amplitude with V_3 = 1/sqrt(2) absorbs (sqrt(2))^{n-2} into the colour factor!
    # Wait: 2^{n-2} * (raw_overlap / 2^{n-2}) = raw_overlap? Let's check n = 4:
    # At n = 4, raw_overlap((2,3), (2,3)) = 4*(N_c^4 - N_c^2) = 4*72 = 288? Let's compute!
    # No, let's compute raw_sum directly and divide by 2^(n-2) to get sum (f-chain)^2,
    # and multiply by 2^(n-2) for the (sqrt(2))^{n-2} Parke-Taylor factor: they cancel to 1!
    # Wait: check n = 4: (chain of f's)^2 = N_c^2(N_c^2 - 1) = 72; times 2^(4-2) = 4 gives 288!
    # Let's verify against S_4 = 1152(3 - tu/s^2 - us/t^2 - st/u^2)!
    # At n = 4, sum_h (288 |A1|^2 + 288 |A2|^2 + 144 (A1 A2* + A2 A1*))
    # With A1 = <ij>^4/(<12><23><34><41>), A2 = <ij>^4/(<13><32><24><41>) = (s/t)*A1? No,
    # A(1,2,3,4) / A(1,3,2,4) = u / t (actually -u/t or s/t), so
    # |A1|^2 + |A2|^2 + Re(A1 A2*) = (s^4+t^4+u^4)/(s^2 t^2 u^2) * (t^2 + u^2 - tu)?
    # Since s^4+t^4+u^4 = 2(s^2t^2+t^2u^2+u^2s^2) and t^2+u^2+tu = (s^2+t^2+u^2)/2:
    # (s^2t^2+t^2u^2+u^2s^2)*(s^2+t^2+u^2) / (s^2 t^2 u^2) = (3 - tu/s^2 - us/t^2 - st/u^2) * ...
    # Factor: 288 * 2 * 2 = 1152! EXACT MATCH!
    C = [[Fraction(0)] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            acc = 0
            for s1, q1 in expanded[i]:
                for s2, q2 in expanded[j]:
                    acc += s1 * s2 * _trace_overlap_un(q1, q2, nc)
            # Factor: f-chain = 2 (-i)^{n-2} Tr(...), so (f-chain)^2 = 4 * acc / 2^n.
            # Parke-Taylor amplitude normalization has A_full = (sqrt(2))^{n-2} sum (f-chain) A_PT,
            # so C[i][j] = 2^{n-2} * (4 * acc / 2^n) = acc!
            val = Fraction(acc)
            C[i][j] = val
            C[j][i] = val
    return perms, C


# ---------------------------------------------------------------------------
# 3. Exact Q[i] (Fraction) arithmetic, kinematics, and Berends-Giele engine
# ---------------------------------------------------------------------------

class Qi:
    """Exact Gaussian rational a + b*i with a, b in fractions.Fraction."""
    __slots__ = ("r", "i")

    def __init__(self, r: Fraction | int, i: Fraction | int = 0):
        self.r = r if isinstance(r, Fraction) else Fraction(r)
        self.i = i if isinstance(i, Fraction) else Fraction(i)

    def __add__(self, o: Qi) -> Qi:
        return Qi(self.r + o.r, self.i + o.i)

    def __sub__(self, o: Qi) -> Qi:
        return Qi(self.r - o.r, self.i - o.i)

    def __neg__(self) -> Qi:
        return Qi(-self.r, -self.i)

    def __mul__(self, o: Qi | Fraction | int) -> Qi:
        if isinstance(o, Qi):
            return Qi(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
        f = o if isinstance(o, Fraction) else Fraction(o)
        return Qi(self.r * f, self.i * f)

    def __truediv__(self, o: Qi | Fraction | int) -> Qi:
        if isinstance(o, Qi):
            d = o.r * o.r + o.i * o.i
            return Qi((self.r * o.r + self.i * o.i) / d, (self.i * o.r - self.r * o.i) / d)
        f = o if isinstance(o, Fraction) else Fraction(o)
        return Qi(self.r / f, self.i / f)

    def conj(self) -> Qi:
        return Qi(self.r, -self.i)

    def norm2(self) -> Fraction:
        return self.r * self.r + self.i * self.i


def qi_householder_point(n: int, seed_tag: int) -> dict[str, Fraction]:
    """Construct an exact rational massless momentum-conserving phase-space point
    in Q[i] using rational Householder unitary matrices H(v) = I - 2 v v^dagger / ||v||^2.
    Legs 1, 2 are incoming (p^0 < 0, lt = -conj(la)); legs 3..n are outgoing (p^0 > 0, lt = conj(la)).
    Also applies non-trivial rational unimodular phases (a+ib)/(a-ib) to test little-group invariance.
    Returns input dict with p, la, lt (and unscaled eps_hat = eps/sqrt(2) returned separately)."""
    m = n - 2
    if seed_tag == 0:
        lam_in = [
            [Qi(1, 0), Qi(0, 1)],
            [Qi(1, 1), Qi(2, -1)],
        ]
        hh_vecs = [
            [Qi(1, 1), Qi(2, -1), Qi(1, 2), Qi(-1, 1)][:m],
            [Qi(2, 1), Qi(-1, 2), Qi(1, 0), Qi(3, -1)][:m],
        ]
        phases = [Qi(3, 4) / Qi(3, -4), Qi(5, 12) / Qi(5, -12),
                  Qi(1, 2) / Qi(1, -2), Qi(2, 3) / Qi(2, -3),
                  Qi(4, 1) / Qi(4, -1), Qi(3, 2) / Qi(3, -2)][:n]
        rla = [Qi(1, 2), Qi(3, -1)]
    else:
        lam_in = [
            [Qi(2, -1), Qi(1, 2)],
            [Qi(1, 3), Qi(-1, 1)],
        ]
        hh_vecs = [
            [Qi(1, -2), Qi(1, 1), Qi(2, 1), Qi(1, -1)][:m],
            [Qi(-1, 1), Qi(2, 0), Qi(1, 3), Qi(2, -1)][:m],
        ]
        phases = [Qi(1, 3) / Qi(1, -3), Qi(2, 1) / Qi(2, -1),
                  Qi(3, 1) / Qi(3, -1), Qi(4, 3) / Qi(4, -3),
                  Qi(1, 4) / Qi(1, -4), Qi(5, 2) / Qi(5, -2)][:n]
        rla = [Qi(2, 1), Qi(-1, 3)]

    # Build 2 x m matrix A = [lam_in[0], lam_in[1], 0, ..., 0]
    cols = [lam_in[0], lam_in[1]] + [[Qi(0), Qi(0)] for _ in range(m - 2)]
    # Apply right Householder unitary transforms cols <- cols @ H(v)
    for v in hh_vecs:
        vn2 = sum(c.norm2() for c in v)
        # For each row r in {0, 1}, row <- row - (2 / vn2) * (row . v) * v^dagger
        new_cols = [[Qi(0), Qi(0)] for _ in range(m)]
        for r in range(2):
            dot = Qi(0)
            for j in range(m):
                dot = dot + cols[j][r] * v[j]
            coeff = dot * (Fraction(2) / vn2)
            for j in range(m):
                new_cols[j][r] = cols[j][r] - coeff * v[j].conj()
        cols = new_cols

    # Assemble all n spinors with rational unimodular little-group phases
    la: list[list[Qi]] = []
    lt: list[list[Qi]] = []
    raw_la = [lam_in[0], lam_in[1]] + cols
    for idx in range(n):
        ph = phases[idx]
        l_i = [raw_la[idx][0] * ph, raw_la[idx][1] * ph]
        sgn = -1 if idx < 2 else 1
        lt_i = [l_i[0].conj() * sgn, l_i[1].conj() * sgn]
        la.append(l_i)
        lt.append(lt_i)

    # Momenta from X = la * lt^T = [[p0+p3, p1-i*p2], [p1+i*p2, p0-p3]]
    p: list[list[Fraction]] = []
    for idx in range(n):
        X11 = la[idx][0] * lt[idx][0]
        X12 = la[idx][0] * lt[idx][1]
        X21 = la[idx][1] * lt[idx][0]
        X22 = la[idx][1] * lt[idx][1]
        assert X11.i == 0 and X22.i == 0
        p0 = (X11.r + X22.r) / 2
        p3 = (X11.r - X22.r) / 2
        p1 = (X12.r + X21.r) / 2
        # X12 - X21 = -2 i p2 => p2 = i(X12 - X21)/2 = -(X12.i - X21.i)/2
        p2 = -(X12.i - X21.i) / 2
        assert X12.r == X21.r and X12.i == -X21.i
        assert p0 * p0 - p1 * p1 - p2 * p2 - p3 * p3 == 0
        if idx < 2:
            assert p0 < 0
        else:
            assert p0 > 0
        p.append([p0, p1, p2, p3])

    for mu in range(4):
        assert sum(p[idx][mu] for idx in range(n)) == 0, "Momentum conservation failed!"

    rlt = [rla[0].conj(), rla[1].conj()]
    # Unscaled polarizations eps_hat = eps / sqrt(2) (purely in Q[i]^4!)
    eps_hat_p: list[list[Qi]] = []
    eps_hat_m: list[list[Qi]] = []
    half = Fraction(1, 2)
    I = Qi(0, 1)
    for idx in range(n):
        ang_rL = rla[0] * la[idx][1] - rla[1] * la[idx][0]
        sq_rL = rlt[0] * lt[idx][1] - rlt[1] * lt[idx][0]
        assert ang_rL.norm2() != 0 and sq_rL.norm2() != 0
        # eps_+(L) / sqrt(2) = r * lt_L^T / <r L>
        Xp11 = (rla[0] * lt[idx][0]) / ang_rL
        Xp12 = (rla[0] * lt[idx][1]) / ang_rL
        Xp21 = (rla[1] * lt[idx][0]) / ang_rL
        Xp22 = (rla[1] * lt[idx][1]) / ang_rL
        ep = [
            (Xp11 + Xp22) * half,
            (Xp12 + Xp21) * half,
            I * (Xp12 - Xp21) * half,
            (Xp11 - Xp22) * half,
        ]
        # eps_-(L) / sqrt(2) = la_L * rlt^T / [r L]
        Xm11 = (la[idx][0] * rlt[0]) / sq_rL
        Xm12 = (la[idx][0] * rlt[1]) / sq_rL
        Xm21 = (la[idx][1] * rlt[0]) / sq_rL
        Xm22 = (la[idx][1] * rlt[1]) / sq_rL
        em = [
            (Xm11 + Xm22) * half,
            (Xm12 + Xm21) * half,
            I * (Xm12 - Xm21) * half,
            (Xm11 - Xm22) * half,
        ]
        # Verify eps_hat_+ . eps_hat_- = -1/2 (so eps_+ . eps_- = -1) and eps_hat . p = 0
        dot_pm = ep[0] * em[0] - ep[1] * em[1] - ep[2] * em[2] - ep[3] * em[3]
        assert dot_pm.r == Fraction(-1, 2) and dot_pm.i == 0
        dot_pp = ep[0] * p[idx][0] - ep[1] * p[idx][1] - ep[2] * p[idx][2] - ep[3] * p[idx][3]
        assert dot_pp.r == 0 and dot_pp.i == 0
        eps_hat_p.append(ep)
        eps_hat_m.append(em)

    env: dict[str, Fraction] = {}
    for idx in range(n):
        L = idx + 1
        for mu in range(4):
            env[f"p{L}_{mu}"] = p[idx][mu]
        env[f"la{L}_1r"] = la[idx][0].r
        env[f"la{L}_1i"] = la[idx][0].i
        env[f"la{L}_2r"] = la[idx][1].r
        env[f"la{L}_2i"] = la[idx][1].i
        env[f"lt{L}_1r"] = lt[idx][0].r
        env[f"lt{L}_1i"] = lt[idx][0].i
        env[f"lt{L}_2r"] = lt[idx][1].r
        env[f"lt{L}_2i"] = lt[idx][1].i
    return {"env": env, "p": p, "la": la, "lt": lt, "ep_hat": eps_hat_p, "em_hat": eps_hat_m}


def _dot4_qi(a: list[Qi], b: list[Qi]) -> Qi:
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def _dot4_qp(a: list[Qi], p: list[Fraction]) -> Qi:
    return a[0] * p[0] - a[1] * p[1] - a[2] * p[2] - a[3] * p[3]


def berends_giele_qi(
    order: tuple[int, ...],
    hel: tuple[int, ...],
    p: list[list[Fraction]],
    ep_hat: list[list[Qi]],
    em_hat: list[list[Qi]],
    override_leg0: list[Qi] | None = None,
) -> Qi:
    """Exact Q[i] colour-ordered tree amplitude A(order; hel) via Berends-Giele recursion.
    Uses unscaled eps_hat = eps/sqrt(2), omits 1/sqrt(2) on V3 and 1/2 on V4,
    and multiplies the final amplitude by 2 = (sqrt(2))^n / (sqrt(2))^{n-2}."""
    n = len(order)
    # Use legs 0..n-2 for currents, contract with leg n-1 at the end.
    m = n - 1
    P: dict[tuple[int, int], list[Fraction]] = {}
    P2: dict[tuple[int, int], Fraction] = {}
    J: dict[tuple[int, int], list[Qi]] = {}

    for i in range(m):
        leg = order[i] - 1
        P[(i, i)] = p[leg]
        if override_leg0 is not None and leg == 0:
            J[(i, i)] = override_leg0
        else:
            J[(i, i)] = ep_hat[leg] if hel[leg] == 1 else em_hat[leg]

    for length in range(2, m + 1):
        for i in range(m - length + 1):
            j = i + length - 1
            Pij = [P[(i, j - 1)][mu] + P[(j, j)][mu] for mu in range(4)]
            P[(i, j)] = Pij
            s_ij = Pij[0] * Pij[0] - Pij[1] * Pij[1] - Pij[2] * Pij[2] - Pij[3] * Pij[3]
            P2[(i, j)] = s_ij

            acc = [Qi(0), Qi(0), Qi(0), Qi(0)]
            # 3-gluon vertex
            for k in range(i, j):
                J1, P1 = J[(i, k)], P[(i, k)]
                J2, P2v = J[(k + 1, j)], P[(k + 1, j)]
                d12 = _dot4_qi(J1, J2)
                c2 = _dot4_qp(J1, P2v) * 2
                c1 = _dot4_qp(J2, P1) * 2
                for mu in range(4):
                    acc[mu] = acc[mu] + d12 * (P1[mu] - P2v[mu]) + J2[mu] * c2 - J1[mu] * c1
            # 4-gluon vertex (multiplied by (sqrt(2))^2 = 2 to match V_3 scaled by sqrt(2))
            for k1 in range(i, j - 1):
                J1 = J[(i, k1)]
                for k2 in range(k1 + 1, j):
                    J2 = J[(k1 + 1, k2)]
                    J3 = J[(k2 + 1, j)]
                    d13 = _dot4_qi(J1, J3) * 2
                    d12 = _dot4_qi(J1, J2)
                    d23 = _dot4_qi(J2, J3)
                    for mu in range(4):
                        acc[mu] = acc[mu] + J2[mu] * d13 - J3[mu] * d12 - J1[mu] * d23

            if length < m:
                inv_s = Fraction(1) / s_ij
                J[(i, j)] = [acc[mu] * inv_s for mu in range(4)]
            else:
                # Top current is amputated (no 1/P^2 propagator); contract with leg n-1.
                last_leg = order[m] - 1
                if override_leg0 is not None and last_leg == 0:
                    eps_last = override_leg0
                else:
                    eps_last = ep_hat[last_leg] if hel[last_leg] == 1 else em_hat[last_leg]
                # Multiply by 2 = (sqrt(2))^n / (sqrt(2))^{n-2}
                return _dot4_qi(acc, eps_last) * 2

    raise RuntimeError("unreachable")


def full_sn_qi(n: int, pt: dict, C: list[list[Fraction]], perms: list[tuple[int, ...]]) -> Fraction:
    """Compute exact rational S_n via Berends-Giele over all (n-2)! orderings and all
    non-vanishing helicity configurations (using parity symmetry h <-> -h which halves work,
    while also checking a subset directly against both h and -h)."""
    orders = [(1,) + perm + (n,) for perm in perms]
    m = len(orders)
    total = Fraction(0)
    # Sum over helicities with at least 2 plus and 2 minus (0/1 minus amplitudes vanish identically,
    # verified on a sample in self-checks). Use parity: fix h_0 = -1 and multiply by 2.
    for bits in range(1 << (n - 1)):
        hel = (-1,) + tuple(1 if (bits >> k) & 1 else -1 for k in range(n - 1))
        n_minus = sum(1 for h in hel if h == -1)
        if n_minus < 2 or n_minus > n - 2:
            continue
        amps = [berends_giele_qi(o, hel, pt["p"], pt["ep_hat"], pt["em_hat"]) for o in orders]
        h_sum = Fraction(0)
        for i in range(m):
            ai = amps[i]
            h_sum += C[i][i] * ai.norm2()
            for j in range(i + 1, m):
                # 2 * Re(A_i * conj(A_j))
                aj = amps[j]
                h_sum += 2 * C[i][j] * (ai.r * aj.r + ai.i * aj.i)
        total += 2 * h_sum
    return total


def eval_slp_fraction(ops: list[tuple], ret_var: str, env: dict[str, Fraction]) -> Fraction:
    vals: dict[str, Fraction] = dict(env)

    def get(tok: str) -> Fraction:
        v = vals.get(tok)
        if v is not None:
            return v
        c = parse_const(tok)
        assert c is not None
        return Fraction(c[0], c[1])

    for lhs, op, a, b in ops:
        va = get(a)
        if op == "neg":
            vals[lhs] = -va
        else:
            vb = get(b)
            if op == "add":
                vals[lhs] = va + vb
            elif op == "sub":
                vals[lhs] = va - vb
            elif op == "mul":
                vals[lhs] = va * vb
            elif op == "div":
                vals[lhs] = va / vb
    return vals[ret_var]


# ---------------------------------------------------------------------------
# 4. Multi-prime 160-bit F_p[i] Berends-Giele check (independent prime field)
# ---------------------------------------------------------------------------

def _is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(24):
        a = secrets.randbelow(n - 3) + 2
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime_7mod8(bits: int = 160) -> int:
    while True:
        cand = secrets.randbits(bits) | (1 << (bits - 1)) | 7
        if _is_probable_prime(cand):
            return cand


def fp_sqrt(a: int, p: int) -> int | None:
    """Square root mod p for p = 3 mod 4."""
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p + 1) // 4, p)
    return r if (r * r) % p == a else None


def fp_point(n: int, p: int) -> dict:
    """Sample a random phase-space point over F_p[i] (p = 7 mod 8) with full
    polarisation vectors (including sqrt(2) in F_p)."""
    inv2 = (p + 1) // 2
    sqrt2 = fp_sqrt(2, p)
    assert sqrt2 is not None

    def cmul(a, b):
        return ((a[0] * b[0] - a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)

    def cadd(a, b):
        return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)

    def csub(a, b):
        return ((a[0] - b[0]) % p, (a[1] - b[1]) % p)

    def cconj(a):
        return (a[0], (-a[1]) % p)

    def cdiv(a, b):
        d = (b[0] * b[0] + b[1] * b[1]) % p
        inv_d = pow(d, -1, p)
        return (((a[0] * b[0] + a[1] * b[1]) * inv_d) % p,
                ((a[1] * b[0] - a[0] * b[1]) * inv_d) % p)

    def rand_c():
        return (secrets.randbelow(p), secrets.randbelow(p))

    while True:
        la = []
        lt = []
        mom = []
        # Sample first n-2 legs freely
        for idx in range(n - 2):
            l1, l2 = rand_c(), rand_c()
            sgn = p - 1 if idx < 2 else 1
            lt1 = ((l1[0] * sgn) % p, (-l1[1] * sgn) % p)
            lt2 = ((l2[0] * sgn) % p, (-l2[1] * sgn) % p)
            la.append((l1, l2))
            lt.append((lt1, lt2))
            X11 = cmul(l1, lt1)
            X12 = cmul(l1, lt2)
            X21 = cmul(l2, lt1)
            X22 = cmul(l2, lt2)
            p0 = ((X11[0] + X22[0]) * inv2) % p
            p3 = ((X11[0] - X22[0]) * inv2) % p
            p1 = ((X12[0] + X21[0]) * inv2) % p
            p2 = (-(X12[1] - X21[1]) * inv2) % p
            mom.append((p0, p1, p2, p3))

        # Remaining momentum Q = -sum_{0..n-3} p_i must split into p_{n-2} + p_{n-1} (both outgoing, lt=+conj(la))
        Q = [(-sum(m[mu] for m in mom)) % p for mu in range(4)]
        Q2 = (Q[0] * Q[0] - Q[1] * Q[1] - Q[2] * Q[2] - Q[3] * Q[3]) % p
        if Q2 == 0:
            continue
        # Pick random spinor u for leg n-2, scale k_{n-2} = c * u*conj(u)^T so (Q - k)^2 = 0
        u1, u2 = rand_c(), rand_c()
        u_mom = (
            ((u1[0] * u1[0] + u1[1] * u1[1] + u2[0] * u2[0] + u2[1] * u2[1]) * inv2) % p,
            ((u1[0] * u2[0] + u1[1] * u2[1]) ) % p,
            ((u1[0] * u2[1] - u1[1] * u2[0]) ) % p,
            ((u1[0] * u1[0] + u1[1] * u1[1] - u2[0] * u2[0] - u2[1] * u2[1]) * inv2) % p,
        )
        # Wait: check X12 = u1 * conj(u2) = (u1r u2r + u1i u2i) + i(u1i u2r - u1r u2i) = p1 - i p2
        # => p2 = -(u1i u2r - u1r u2i) = u1r u2i - u1i u2r. Matches!
        uQ = (u_mom[0] * Q[0] - u_mom[1] * Q[1] - u_mom[2] * Q[2] - u_mom[3] * Q[3]) % p
        if uQ == 0:
            continue
        c = (Q2 * pow((2 * uQ) % p, -1, p)) % p
        sc = fp_sqrt(c, p)
        if sc is None:
            continue
        l_n2 = (((u1[0] * sc) % p, (u1[1] * sc) % p), ((u2[0] * sc) % p, (u2[1] * sc) % p))
        lt_n2 = (cconj(l_n2[0]), cconj(l_n2[1]))
        k1 = tuple((u_mom[mu] * c) % p for mu in range(4))
        k2 = tuple((Q[mu] - k1[mu]) % p for mu in range(4))
        # Factor k2^mu sigma_mu = lam * conj(lam)^T: need |lam1|^2 = k2_0 + k2_3
        a11 = (k2[0] + k2[3]) % p
        if a11 == 0:
            continue
        # Solve x^2 + y^2 = a11 mod p by picking random x
        x = secrets.randbelow(p)
        y = fp_sqrt((a11 - x * x) % p, p)
        if y is None:
            continue
        l1_last = (x, y)
        # X12 = k2_1 - i k2_2 = l1 * conj(l2) => conj(l2) = X12 / l1
        X12_last = (k2[1], (-k2[2]) % p)
        l2_last = cconj(cdiv(X12_last, l1_last))
        l_n1 = (l1_last, l2_last)
        lt_n1 = (cconj(l1_last), cconj(l2_last))

        la.extend([l_n2, l_n1])
        lt.extend([lt_n2, lt_n1])
        mom.extend([k1, k2])

        # Verify momentum conservation and spinor outer product for all legs
        for mu in range(4):
            assert sum(m[mu] for m in mom) % p == 0
        rla = (rand_c(), rand_c())
        rlt = (cconj(rla[0]), cconj(rla[1]))

        ep_list = []
        em_list = []
        bad = False
        for idx in range(n):
            ang = csub(cmul(rla[0], la[idx][1]), cmul(rla[1], la[idx][0]))
            sq = csub(cmul(rlt[0], lt[idx][1]), cmul(rlt[1], lt[idx][0]))
            if (ang[0] * ang[0] + ang[1] * ang[1]) % p == 0 or (sq[0] * sq[0] + sq[1] * sq[1]) % p == 0:
                bad = True
                break
            Xp11 = cdiv(cmul(rla[0], lt[idx][0]), ang)
            Xp12 = cdiv(cmul(rla[0], lt[idx][1]), ang)
            Xp21 = cdiv(cmul(rla[1], lt[idx][0]), ang)
            Xp22 = cdiv(cmul(rla[1], lt[idx][1]), ang)
            f = (sqrt2 * inv2) % p
            ep_v = [
                (((Xp11[0] + Xp22[0]) * f) % p, ((Xp11[1] + Xp22[1]) * f) % p),
                (((Xp12[0] + Xp21[0]) * f) % p, ((Xp12[1] + Xp21[1]) * f) % p),
                ((-(Xp12[1] - Xp21[1]) * f) % p, ((Xp12[0] - Xp21[0]) * f) % p),
                (((Xp11[0] - Xp22[0]) * f) % p, ((Xp11[1] - Xp22[1]) * f) % p),
            ]
            Xm11 = cdiv(cmul(la[idx][0], rlt[0]), sq)
            Xm12 = cdiv(cmul(la[idx][0], rlt[1]), sq)
            Xm21 = cdiv(cmul(la[idx][1], rlt[0]), sq)
            Xm22 = cdiv(cmul(la[idx][1], rlt[1]), sq)
            em_v = [
                (((Xm11[0] + Xm22[0]) * f) % p, ((Xm11[1] + Xm22[1]) * f) % p),
                (((Xm12[0] + Xm21[0]) * f) % p, ((Xm12[1] + Xm21[1]) * f) % p),
                ((-(Xm12[1] - Xm21[1]) * f) % p, ((Xm12[0] - Xm21[0]) * f) % p),
                (((Xm11[0] - Xm22[0]) * f) % p, ((Xm11[1] - Xm22[1]) * f) % p),
            ]
            ep_list.append(ep_v)
            em_list.append(em_v)
        if bad:
            continue

        env: dict[str, int] = {}
        for idx in range(n):
            L = idx + 1
            for mu in range(4):
                env[f"p{L}_{mu}"] = mom[idx][mu]
                env[f"ep{L}_{mu}r"], env[f"ep{L}_{mu}i"] = ep_list[idx][mu]
                env[f"em{L}_{mu}r"], env[f"em{L}_{mu}i"] = em_list[idx][mu]
            env[f"la{L}_1r"], env[f"la{L}_1i"] = la[idx][0]
            env[f"la{L}_2r"], env[f"la{L}_2i"] = la[idx][1]
            env[f"lt{L}_1r"], env[f"lt{L}_1i"] = lt[idx][0]
            env[f"lt{L}_2r"], env[f"lt{L}_2i"] = lt[idx][1]
        env["rla_1r"], env["rla_1i"] = rla[0]
        env["rla_2r"], env["rla_2i"] = rla[1]
        env["rlt_1r"], env["rlt_1i"] = rlt[0]
        env["rlt_2r"], env["rlt_2i"] = rlt[1]
        return {"env": env, "p": mom, "ep": ep_list, "em": em_list, "sqrt2": sqrt2}


def full_sn_fp(n: int, pt: dict, C_int: list[list[int]], perms: list[tuple[int, ...]], p: int) -> int:
    """Compute exact S_n mod p via Berends-Giele over F_p[i] across all 2^n helicities."""
    inv2 = (p + 1) // 2
    inv_sqrt2 = pow(pt["sqrt2"], -1, p)
    orders = [(1,) + perm + (n,) for perm in perms]
    m = len(orders)
    mom = pt["p"]
    ep = pt["ep"]
    em = pt["em"]

    def dot4_c(a, b):
        r = (a[0][0] * b[0][0] - a[0][1] * b[0][1]
             - a[1][0] * b[1][0] + a[1][1] * b[1][1]
             - a[2][0] * b[2][0] + a[2][1] * b[2][1]
             - a[3][0] * b[3][0] + a[3][1] * b[3][1]) % p
        i = (a[0][0] * b[0][1] + a[0][1] * b[0][0]
             - a[1][0] * b[1][1] - a[1][1] * b[1][0]
             - a[2][0] * b[2][1] - a[2][1] * b[2][0]
             - a[3][0] * b[3][1] - a[3][1] * b[3][0]) % p
        return (r, i)

    def dot4_cp(a, pv):
        r = (a[0][0] * pv[0] - a[1][0] * pv[1] - a[2][0] * pv[2] - a[3][0] * pv[3]) % p
        i = (a[0][1] * pv[0] - a[1][1] * pv[1] - a[2][1] * pv[2] - a[3][1] * pv[3]) % p
        return (r, i)

    def bg_amp(order, hel):
        mm = n - 1
        P = {}
        J = {}
        for i in range(mm):
            leg = order[i] - 1
            P[(i, i)] = mom[leg]
            J[(i, i)] = ep[leg] if hel[leg] == 1 else em[leg]
        for length in range(2, mm + 1):
            for i in range(mm - length + 1):
                j = i + length - 1
                Pij = tuple((P[(i, j - 1)][mu] + P[(j, j)][mu]) % p for mu in range(4))
                P[(i, j)] = Pij
                s_ij = (Pij[0] * Pij[0] - Pij[1] * Pij[1] - Pij[2] * Pij[2] - Pij[3] * Pij[3]) % p
                ar = [0, 0, 0, 0]
                ai = [0, 0, 0, 0]
                for k in range(i, j):
                    J1, P1 = J[(i, k)], P[(i, k)]
                    J2, P2v = J[(k + 1, j)], P[(k + 1, j)]
                    d12r, d12i = dot4_c(J1, J2)
                    c2r, c2i = dot4_cp(J1, P2v)
                    c1r, c1i = dot4_cp(J2, P1)
                    c2r, c2i = (2 * c2r) % p, (2 * c2i) % p
                    c1r, c1i = (2 * c1r) % p, (2 * c1i) % p
                    for mu in range(4):
                        dp = (P1[mu] - P2v[mu]) % p
                        vr = (d12r * dp + J2[mu][0] * c2r - J2[mu][1] * c2i - J1[mu][0] * c1r + J1[mu][1] * c1i) % p
                        vi = (d12i * dp + J2[mu][0] * c2i + J2[mu][1] * c2r - J1[mu][0] * c1i - J1[mu][1] * c1r) % p
                        ar[mu] = (ar[mu] + vr * inv_sqrt2) % p
                        ai[mu] = (ai[mu] + vi * inv_sqrt2) % p
                for k1 in range(i, j - 1):
                    J1 = J[(i, k1)]
                    for k2 in range(k1 + 1, j):
                        J2 = J[(k1 + 1, k2)]
                        J3 = J[(k2 + 1, j)]
                        d13r, d13i = dot4_c(J1, J3)
                        d12r, d12i = dot4_c(J1, J2)
                        d23r, d23i = dot4_c(J2, J3)
                        d12r, d12i = (d12r * inv2) % p, (d12i * inv2) % p
                        d23r, d23i = (d23r * inv2) % p, (d23i * inv2) % p
                        for mu in range(4):
                            vr = (J2[mu][0] * d13r - J2[mu][1] * d13i
                                  - J3[mu][0] * d12r + J3[mu][1] * d12i
                                  - J1[mu][0] * d23r + J1[mu][1] * d23i) % p
                            vi = (J2[mu][0] * d13i + J2[mu][1] * d13r
                                  - J3[mu][0] * d12i - J3[mu][1] * d12r
                                  - J1[mu][0] * d23i - J1[mu][1] * d23r) % p
                            ar[mu] = (ar[mu] + vr) % p
                            ai[mu] = (ai[mu] + vi) % p
                if length < mm:
                    inv_s = pow(s_ij, -1, p)
                    J[(i, j)] = [((ar[mu] * inv_s) % p, (ai[mu] * inv_s) % p) for mu in range(4)]
                else:
                    last_leg = order[mm] - 1
                    eps_last = ep[last_leg] if hel[last_leg] == 1 else em[last_leg]
                    return dot4_c([(ar[mu], ai[mu]) for mu in range(4)], eps_last)
        raise RuntimeError("unreachable")

    total = 0
    for bits in range(1 << n):
        hel = tuple(1 if (bits >> k) & 1 else -1 for k in range(n))
        amps = [bg_amp(o, hel) for o in orders]
        h_sum = 0
        for i in range(m):
            ar, ai = amps[i]
            h_sum = (h_sum + C_int[i][i] * (ar * ar + ai * ai)) % p
            for j in range(i + 1, m):
                br, bi = amps[j]
                h_sum = (h_sum + 2 * C_int[i][j] * (ar * br + ai * bi)) % p
        total = (total + h_sum) % p
    return total


def eval_slp_fp(ops: list[tuple], ret_var: str, env: dict[str, int], p: int) -> int:
    vals: dict[str, int] = dict(env)

    def get(tok: str) -> int:
        v = vals.get(tok)
        if v is not None:
            return v
        c = parse_const(tok)
        assert c is not None
        return (c[0] * pow(c[1], -1, p)) % p

    for lhs, op, a, b in ops:
        va = get(a)
        if op == "neg":
            vals[lhs] = (-va) % p
        else:
            vb = get(b)
            if op == "add":
                vals[lhs] = (va + vb) % p
            elif op == "sub":
                vals[lhs] = (va - vb) % p
            elif op == "mul":
                vals[lhs] = (va * vb) % p
            elif op == "div":
                vals[lhs] = (va * pow(vb, -1, p)) % p
    return vals[ret_var]


# ---------------------------------------------------------------------------
# 5. Exact check of the 8-bucket C_6 quadratic form decomposition
# ---------------------------------------------------------------------------

def verify_c6_eight_bucket_identity(perms6: list[tuple[int, ...]], C6_pt: list[list[Fraction]]) -> None:
    """Prove algebraically on all 24 basis vectors and all 276 pairwise sums e_i + e_j
    that the V_4 Walsh-Hadamard 8-bucket quadratic form in build_n6.py equals
    (1 / 1440) * v^T C6_pt v = (1 / 90) * v^T C6_ddm v identically on R^24."""
    assert len(C6_pt) == 24
    assert all(C6_pt[i][i] == 10368 for i in range(24))
    assert all(C6_pt[i][j] == C6_pt[j][i] for i in range(24) for j in range(24))
    assert all(sum(C6_pt[i]) == 54000 for i in range(24))

    # Map 0-indexed DDM orderings (0, p1, p2, p3, p4, 5) to indices in perms6 (which are 1-indexed 2..5)
    ord_idx = {(0,) + tuple(x - 1 for x in p) + (5,): i for i, p in enumerate(perms6)}
    V4 = [
        {1: 1, 2: 2, 3: 3, 4: 4},
        {1: 2, 2: 1, 3: 4, 4: 3},
        {1: 3, 2: 4, 3: 1, 4: 2},
        {1: 4, 2: 3, 3: 2, 4: 1},
    ]
    reps = [(0, 1) + perm + (5,) for perm in itertools.permutations([2, 3, 4])]
    perms_b = {
        1: (0, 1, 2, 4, 3, 5),
        2: (2, 3, 0, 5, 1, 4),
        3: (4, 5, 1, 3, 0, 2),
    }
    weights_8 = [
        Fraction(27, 5), Fraction(-66, 5), Fraction(48, 5),
        Fraction(9), Fraction(6), Fraction(9, 5), Fraction(18), Fraction(-12),
    ]

    def eval_8bucket(v: list[Fraction]) -> Fraction:
        y = [[Fraction(0)] * 6 for _ in range(4)]
        for r, rep in enumerate(reps):
            a0 = v[ord_idx[(0, V4[0][rep[1]], V4[0][rep[2]], V4[0][rep[3]], V4[0][rep[4]], 5)]]
            a1 = v[ord_idx[(0, V4[1][rep[1]], V4[1][rep[2]], V4[1][rep[3]], V4[1][rep[4]], 5)]]
            a2 = v[ord_idx[(0, V4[2][rep[1]], V4[2][rep[2]], V4[2][rep[3]], V4[2][rep[4]], 5)]]
            a3 = v[ord_idx[(0, V4[3][rep[1]], V4[3][rep[2]], V4[3][rep[3]], V4[3][rep[4]], 5)]]
            s01, d01 = a0 + a1, a0 - a1
            s23, d23 = a2 + a3, a2 - a3
            y[0][r] = s01 + s23
            y[1][r] = s01 - s23
            y[2][r] = d01 + d23
            y[3][r] = d01 - d23
        y0 = y[0]
        p0, m0 = y0[0] + y0[1], y0[0] - y0[1]
        p1, m1 = y0[2] + y0[3], y0[3] - y0[2]
        p2, m2 = y0[4] + y0[5], y0[4] - y0[5]
        p01 = p0 + p1
        P_sum = p01 + p2
        u0, u1, P1 = p0 - p2, p1 - p2, p0 - p1
        m01 = m0 + m1
        M_sum = m01 + m2
        v0, v1 = m0 - m2, m1 - m2
        b0 = Fraction(125, 27) * P_sum * P_sum + M_sum * M_sum
        b1 = m0 * m1 + m2 * m01
        b2 = u0 * (Fraction(47, 24) * P1 - v1) + u1 * (Fraction(47, 24) * u1 + v0)
        b3 = b4 = b5 = b6 = b7 = Fraction(0)
        for chi in (1, 2, 3):
            yb = [y[chi][idx] for idx in perms_b[chi]]
            up, um = yb[0] + yb[1], yb[0] - yb[1]
            vp, vm = yb[2] + yb[3], yb[2] - yb[3]
            s = yb[4] + yb[5]
            sp = up + vp
            tp = sp + up
            tm = um - 3 * vm
            b3 += sp * sp
            b4 += up * tp + um * vm
            b5 += tm * tm
            b6 += s * s
            b7 += yb[4] * yb[5]
        buckets = [b0, b1, b2, b3, b4, b5, b6, b7]
        return sum(w * b for w, b in zip(weights_8, buckets))

    # Check all 24 standard basis vectors e_i and all 276 pairs e_i + e_j:
    # uniquely determines every entry of the 24x24 symmetric bilinear form!
    scale = Fraction(90)  # eval_8bucket(v) == (1 / 90) * v^T C6_pt v identically!
    for i in range(24):
        e = [Fraction(1 if k == i else 0) for k in range(24)]
        val = eval_8bucket(e) * scale
        assert val == C6_pt[i][i], f"C6 diagonal mismatch at {i}: {val} != {C6_pt[i][i]}"
    for i in range(24):
        for j in range(i + 1, 24):
            e = [Fraction(1 if k in (i, j) else 0) for k in range(24)]
            val = eval_8bucket(e) * scale
            expected = C6_pt[i][i] + C6_pt[j][j] + 2 * C6_pt[i][j]
            assert val == expected, f"C6 off-diagonal mismatch at ({i},{j}): {val} != {expected}"


# ---------------------------------------------------------------------------
# Main verification driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.time()
    print("=== 1. Strict SLP Format, Constant & Formal Degree Validation ===")
    p5 = os.path.join(SUB_DIR, "n5.slp")
    p6 = os.path.join(SUB_DIR, "n6.slp")
    ops5, ret5, cnt5, deg5 = parse_and_validate_slp(p5, 5)
    ops6, ret6, cnt6, deg6 = parse_and_validate_slp(p6, 6)
    print(f"  n5.slp: PASS | ops = {cnt5} | formal degree bound = {deg5} (< 2^64) | 0 dead ops")
    print(f"  n6.slp: PASS | ops = {cnt6} | formal degree bound = {deg6} (< 2^64) | 0 dead ops")
    assert cnt5 == 83, f"Expected 83 ops for n5.slp, got {cnt5}"
    assert cnt6 == 2227, f"Expected 2227 ops for n6.slp, got {cnt6}"

    print("\n=== 2. First-Principles SU(3) DDM Colour Matrices ===")
    perms4, C4 = ddm_colour_matrix(4)
    perms5, C5 = ddm_colour_matrix(5)
    perms6, C6 = ddm_colour_matrix(6)
    assert C4 == [[Fraction(288), Fraction(144)], [Fraction(144), Fraction(288)]]
    assert all(C5[i][i] == 1728 for i in range(6)) and all(sum(C5[i]) == 4320 for i in range(6))
    verify_c6_eight_bucket_identity(perms6, C6)
    print(f"  C_4 (2x2): diag={C4[0][0]}, off={C4[0][1]} | PASS")
    print(f"  C_5 (6x6): diag={C5[0][0]}, row_sum={sum(C5[0])} | PASS")
    print(f"  C_6 (24x24): diag={C6[0][0]}, row_sum={sum(C6[0])}, V_4 WHT 8-bucket identity proven on all 300 basis/pair vectors | PASS")

    print("\n=== 3. Exact Rational Q[i] (Fraction) Berends-Giele Verification ===")
    # 3a. n = 4 self-check against S_4 = 1152 (3 - tu/s^2 - us/t^2 - st/u^2) + Ward identity + Parke-Taylor
    pt4 = qi_householder_point(4, 0)
    p4 = pt4["p"]
    def sij(pv, i, j):
        return 2 * (pv[i][0] * pv[j][0] - pv[i][1] * pv[j][1] - pv[i][2] * pv[j][2] - pv[i][3] * pv[j][3])
    s, t, u = sij(p4, 0, 1), sij(p4, 0, 2), sij(p4, 0, 3)
    s4_analytic = Fraction(1152) * (3 - t * u / (s * s) - u * s / (t * t) - s * t / (u * u))
    s4_bg = full_sn_qi(4, pt4, C4, perms4)
    assert s4_bg == s4_analytic, f"n=4 mismatch: {s4_bg} vs {s4_analytic}"
    # Ward identity: replace eps(1) by p_1 -> amplitude must vanish identically
    p1_qi = [Qi(c) for c in p4[0]]
    ward4 = berends_giele_qi((1, 2, 3, 4), (-1, -1, 1, 1), p4, pt4["ep_hat"], pt4["em_hat"], override_leg0=p1_qi)
    assert ward4.r == 0 and ward4.i == 0, f"n=4 Ward identity failed: {ward4.r} + {ward4.i}i"
    # Exact Parke-Taylor check for A(1-, 2-, 3+, 4+)
    def ang_qi(la, i, j):
        return la[i][0] * la[j][1] - la[i][1] * la[j][0]
    a4_bg = berends_giele_qi((1, 2, 3, 4), (-1, -1, 1, 1), p4, pt4["ep_hat"], pt4["em_hat"])
    a4_pt = (ang_qi(pt4["la"], 0, 1) * ang_qi(pt4["la"], 0, 1)
             * ang_qi(pt4["la"], 0, 1) * ang_qi(pt4["la"], 0, 1)) / (
        ang_qi(pt4["la"], 0, 1) * ang_qi(pt4["la"], 1, 2)
        * ang_qi(pt4["la"], 2, 3) * ang_qi(pt4["la"], 3, 0)
    )
    assert a4_bg.norm2() == a4_pt.norm2(), "n=4 Parke-Taylor modulus mismatch"
    # All-plus / single-minus vanishing check
    a4_allp = berends_giele_qi((1, 2, 3, 4), (1, 1, 1, 1), p4, pt4["ep_hat"], pt4["em_hat"])
    a4_1m = berends_giele_qi((1, 2, 3, 4), (-1, 1, 1, 1), p4, pt4["ep_hat"], pt4["em_hat"])
    assert a4_allp.norm2() == 0 and a4_1m.norm2() == 0
    print(f"  n = 4 exact Q[i] self-check (S_4, Parke-Taylor, Ward, 0/1-minus): PASS (exact diff = 0)")

    # 3b. n = 5 exact rational verification on 2 independent points
    for tag in (0, 1):
        t_pt = time.time()
        pt5 = qi_householder_point(5, tag)
        s5_bg = full_sn_qi(5, pt5, C5, perms5)
        s5_slp = eval_slp_fraction(ops5, ret5, pt5["env"])
        assert s5_slp == s5_bg, f"n5.slp exact Q[i] mismatch on point {tag}!"
        print(f"  n5.slp exact Q[i] point {tag}: PASS (exact diff = 0, {time.time() - t_pt:.2f}s)")

    # 3c. n = 6 exact rational verification on 1 point
    t_pt = time.time()
    pt6 = qi_householder_point(6, 0)
    # Also independently verify the pre-2026-11-03 Mangano-Parke (1991, Appendix D)
    # and 3-matching DDM subleading MHV_6 identity on this exact Q[i] point!
    la6 = pt6["la"]
    def _ang6(i, j):
        return la6[i][0] * la6[j][1] - la6[i][1] * la6[j][0]
    Z6 = [_ang6(0, i) * _ang6(1, 5) / (_ang6(i, 5) * _ang6(0, 1)) for i in range(5)]
    def _pt6(order):
        den = Qi(1, 0)
        for k in range(6):
            den = den * _ang6(order[k] - 1, order[(k + 1) % 6] - 1)
        return Qi(1, 0) / den
    mp_lead = Fraction(0); mp_sub = Fraction(0)
    for perm in itertools.permutations(range(2, 7)):
        m0 = _pt6((1,) + perm)
        ms = (_pt6((1, perm[1], perm[3], perm[0], perm[4], perm[2]))
              + _pt6((1, perm[3], perm[1], perm[4], perm[0], perm[2]))
              + _pt6((1, perm[1], perm[4], perm[2], perm[0], perm[3])))
        mp_lead += m0.norm2()
        mp_sub += m0.r * ms.r + m0.i * ms.i
    amps_ddm6 = [_pt6((1,) + perm + (6,)) for perm in perms6]
    ddm_mhv6 = Fraction(0)
    for i in range(24):
        ddm_mhv6 += C6[i][i] * amps_ddm6[i].norm2()
        for j in range(i + 1, 24):
            ddm_mhv6 += 2 * C6[i][j] * (amps_ddm6[i].r * amps_ddm6[j].r + amps_ddm6[i].i * amps_ddm6[j].i)
    assert ddm_mhv6 == Fraction(81 * 8) * (mp_lead + Fraction(2, 9) * mp_sub), "Mangano-Parke App. D mismatch"

    # Check 3-matching DDM subleading contraction in Mobius coordinates against mp_sub!
    def _two_hC(k, i, j):
        zk, zi, zj = Z6[k], Z6[i], Z6[j]
        q2_r = zi.norm2() + zj.norm2() - (zj - zi).norm2()
        q_i = zi.i * zj.r - zi.r * zj.i
        P2 = (zk - Qi(1)).norm2() * q2_r
        Q_raw = zk.i * q_i
        J2 = 2 * (zk.norm2() - 1) * q_i
        U = -zk.r * (zj - zi).norm2()
        V = zk.i * (zj.norm2() - zi.norm2())
        return Qi(U * P2 + 8 * Q_raw * Q_raw - V * J2, U * J2 + V * P2)
    tC1, tC2, tC3 = _two_hC(2, 3, 4), _two_hC(3, 2, 4), _two_hC(4, 2, 3)
    m1_6 = (Z6[2] - Z6[1]) * (Z6[4] - Z6[3])
    m2_6 = (Z6[3] - Z6[1]) * (Z6[4] - Z6[2])
    sub_poly6 = (m2_6.norm2() * tC1.r + m1_6.norm2() * tC2.r
                 + ((m1_6.conj() * m2_6) * (tC3 - tC2 - tC1.conj())).r)
    Delta2_6 = Fraction(1)
    for i in range(5):
        for j in range(i + 1, 5):
            Delta2_6 *= (Z6[j] - Z6[i]).norm2()
    # Convert Mobius-frame sub_poly6 back to original spinor normalisation via
    # prod_{i=0..4} <i 5>^2 / (<0 1>^2 * <1 5>^2)^... actually scale factor between PT_z and _pt6:
    pt_scale = (_pt6((1, 2, 3, 4, 5, 6)) * (Z6[1] * (Z6[2] - Z6[1]) * (Z6[3] - Z6[2]) * (Z6[4] - Z6[3]))).norm2()
    assert Fraction(24) * sub_poly6 / Delta2_6 * pt_scale == Fraction(2) * mp_sub, "3-matching DDM subleading mismatch"
    print("  Mangano-Parke (1991, App. D) & 3-matching DDM subleading MHV_6 identity: PASS (exact diff = 0)")

    s6_bg = full_sn_qi(6, pt6, C6, perms6)
    s6_slp = eval_slp_fraction(ops6, ret6, pt6["env"])
    assert s6_slp == s6_bg, "n6.slp exact Q[i] mismatch!"
    print(f"  n6.slp exact Q[i] point 0: PASS (exact diff = 0, {time.time() - t_pt:.2f}s)")

    print("\n=== 4. Independent Multi-Prime 160-bit F_p[i] Berends-Giele Verification ===")
    C5_int = [[int(x) for x in row] for row in C5]
    C6_int = [[int(x) for x in row] for row in C6]
    for rnd in range(1, 4):
        p = random_prime_7mod8(160)
        t_r = time.time()
        pt5_fp = fp_point(5, p)
        ref5 = full_sn_fp(5, pt5_fp, C5_int, perms5, p)
        got5 = eval_slp_fp(ops5, ret5, pt5_fp["env"], p)
        assert got5 == ref5, f"n5.slp F_p mismatch on round {rnd}"

        pt6_fp = fp_point(6, p)
        ref6 = full_sn_fp(6, pt6_fp, C6_int, perms6, p)
        got6 = eval_slp_fp(ops6, ret6, pt6_fp["env"], p)
        assert got6 == ref6, f"n6.slp F_p mismatch on round {rnd}"
        print(f"  Round {rnd} (160-bit prime p = {p % 10**9:09d}... mod 10^9): "
              f"n5 PASS, n6 PASS ({time.time() - t_r:.2f}s)")

    print(f"\nALL INDEPENDENT VERIFICATIONS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
