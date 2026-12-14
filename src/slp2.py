"""SLP2: Rational-scale-folding, sign-tracking, canonical-CSE straight-line program compiler.

Every value is represented as Val(node, scale) = scale * node (or pure rational `scale` if node is None).
- Unary negation, rational scaling, complex conjugation, and multiplication by i cost zero emitted ops.
- Subtraction is canonicalized so sub(b, a) reuses sub(a, b) with flipped sign.
- Scales are materialized only when required by add/sub of mismatched scales, explicit norm_val(),
  safety bounds, or the final return statement.
- Respects all Problem 42 SLP format rules: ASCII only, |num|, den < 2^64, formal degree < 2^64,
  <= 400 chars/line, single assignment, zero dead code.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import itertools

MAX_CONST_SAFE = 1 << 62


def input_names(n: int) -> list[str]:
    """Return the 28*n + 8 SLP input variable names for n-gluon scattering."""
    out: list[str] = []
    for L in range(1, n + 1):
        out += [f"p{L}_{mu}" for mu in range(4)]
        for a in (1, 2):
            out += [f"la{L}_{a}r", f"la{L}_{a}i"]
        for a in (1, 2):
            out += [f"lt{L}_{a}r", f"lt{L}_{a}i"]
        for mu in range(4):
            out += [f"ep{L}_{mu}r", f"ep{L}_{mu}i"]
        for mu in range(4):
            out += [f"em{L}_{mu}r", f"em{L}_{mu}i"]
    out += [
        "rla_1r", "rla_1i", "rla_2r", "rla_2i",
        "rlt_1r", "rlt_1i", "rlt_2r", "rlt_2i",
    ]
    return out


def ddm_orderings(n: int) -> list[tuple[int, ...]]:
    """Return the (n-2)! Del Duca-Dixon-Maltoni colour orderings (0, perm(1..n-2), n-1)."""
    return [(0,) + s + (n - 1,) for s in itertools.permutations(range(1, n - 1))]


@dataclass(frozen=True)
class Val:
    node: str | None   # None denotes a pure rational constant equal to `scale`
    scale: Fraction


def _fmt_frac(f: Fraction) -> str:
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def _scale_ok(f: Fraction) -> bool:
    return abs(f.numerator) < MAX_CONST_SAFE and f.denominator < MAX_CONST_SAFE


class SLP2:
    def __init__(self, inputs: list[str]):
        self.inputs = set(inputs)
        self.ops: list[tuple[str, str, str, str | None]] = []
        self.defs: dict[str, tuple[str, str, str | None]] = {}
        self.cse: dict[tuple, str] = {}
        self._cnt = 0
        self._stage_of_var: dict[str, str] = {}
        self._cur_stage = "init"

    def set_stage(self, name: str) -> None:
        self._cur_stage = name

    def c(self, val: int | Fraction) -> Val:
        return Val(None, Fraction(val))

    def inp(self, name: str) -> Val:
        assert name in self.inputs, f"Unknown input {name}"
        return Val(name, Fraction(1))

    def _emit(self, op: str, a: str, b: str | None = None) -> str:
        if op in ("add", "mul") and b is not None and a > b:
            a, b = b, a
        key = (op, a, b)
        hit = self.cse.get(key)
        if hit is not None:
            return hit
        self._cnt += 1
        dst = f"v{self._cnt}"
        self.ops.append((dst, op, a, b))
        self.defs[dst] = (op, a, b)
        self.cse[key] = dst
        self._stage_of_var[dst] = self._cur_stage
        return dst

    def _mat_scale(self, v: Val) -> Val:
        if v.node is None or v.scale == 1:
            return v
        if v.scale == 0:
            return Val(None, Fraction(0))
        if v.scale == -1:
            return Val(self._emit("neg", v.node), Fraction(1))
        return Val(self._emit("mul", v.node, _fmt_frac(v.scale)), Fraction(1))

    def _clamp(self, v: Val) -> Val:
        if v.node is None or _scale_ok(v.scale):
            return v
        return self._mat_scale(v)

    def neg(self, x: Val) -> Val:
        return Val(x.node, -x.scale)

    def scale(self, x: Val, f: int | Fraction) -> Val:
        f = Fraction(f)
        if f == 0:
            return Val(None, Fraction(0))
        return self._clamp(Val(x.node, x.scale * f))

    def add(self, x: Val, y: Val) -> Val:
        if x.scale == 0:
            return y
        if y.scale == 0:
            return x
        if x.node is None and y.node is None:
            return Val(None, x.scale + y.scale)
        if x.node == y.node:
            s = x.scale + y.scale
            return Val(None, Fraction(0)) if s == 0 else self._clamp(Val(x.node, s))
        if x.node is None:
            x, y = y, x
        if y.node is None:
            r = y.scale / x.scale
            if _scale_ok(r):
                if r < 0:
                    return self._clamp(Val(self._emit("sub", x.node, _fmt_frac(-r)), x.scale))
                return self._clamp(Val(self._emit("add", x.node, _fmt_frac(r)), x.scale))
            xm = self._mat_scale(x)
            return Val(self._emit("add", xm.node, _fmt_frac(y.scale)), Fraction(1))
        if x.scale == y.scale:
            return self._clamp(Val(self._emit("add", x.node, y.node), x.scale))
        if x.scale == -y.scale:
            if x.node < y.node:
                return self._clamp(Val(self._emit("sub", x.node, y.node), x.scale))
            return self._clamp(Val(self._emit("sub", y.node, x.node), -x.scale))
        r12 = x.scale / y.scale
        r21 = y.scale / x.scale
        if _scale_ok(r12) and (
            not _scale_ok(r21)
            or (r12.denominator < r21.denominator)
            or (r12.denominator == r21.denominator and abs(r12.numerator) <= abs(r21.numerator))
        ):
            if r12 == 2:
                t = self._emit("add", x.node, x.node)
                return self._clamp(Val(self._emit("add", t, y.node), y.scale))
            if r12 == -2:
                t = self._emit("add", x.node, x.node)
                return self._clamp(Val(self._emit("sub", y.node, t), y.scale))
            if r12 < 0:
                t = self._emit("mul", x.node, _fmt_frac(-r12))
                return self._clamp(Val(self._emit("sub", y.node, t), y.scale))
            t = self._emit("mul", x.node, _fmt_frac(r12))
            return self._clamp(Val(self._emit("add", t, y.node), y.scale))
        if _scale_ok(r21):
            if r21 == 2:
                t = self._emit("add", y.node, y.node)
                return self._clamp(Val(self._emit("add", x.node, t), x.scale))
            if r21 == -2:
                t = self._emit("add", y.node, y.node)
                return self._clamp(Val(self._emit("sub", x.node, t), x.scale))
            if r21 < 0:
                t = self._emit("mul", y.node, _fmt_frac(-r21))
                return self._clamp(Val(self._emit("sub", x.node, t), x.scale))
            t = self._emit("mul", y.node, _fmt_frac(r21))
            return self._clamp(Val(self._emit("add", x.node, t), x.scale))
        xm = self._mat_scale(x)
        ym = self._mat_scale(y)
        return Val(self._emit("add", xm.node, ym.node), Fraction(1))

    def sub(self, x: Val, y: Val) -> Val:
        return self.add(x, self.neg(y))

    def mul(self, x: Val, y: Val) -> Val:
        if x.scale == 0 or y.scale == 0:
            return Val(None, Fraction(0))
        if x.node is None:
            return self.scale(y, x.scale)
        if y.node is None:
            return self.scale(x, y.scale)
        s = x.scale * y.scale
        if _scale_ok(s):
            return Val(self._emit("mul", x.node, y.node), s)
        xm = self._mat_scale(x)
        ym = self._mat_scale(y)
        return Val(self._emit("mul", xm.node, ym.node), Fraction(1))

    def div(self, x: Val, y: Val) -> Val:
        assert y.scale != 0, "Division by zero constant"
        if x.scale == 0:
            return Val(None, Fraction(0))
        if y.node is None:
            return self.scale(x, Fraction(1) / y.scale)
        if x.node == y.node:
            return Val(None, x.scale / y.scale)
        if x.node is None:
            s = x.scale / y.scale
            if _scale_ok(s):
                return Val(self._emit("div", "1", y.node), s)
            return Val(self._emit("div", _fmt_frac(x.scale), self._mat_scale(y).node), Fraction(1))
        s = x.scale / y.scale
        if _scale_ok(s):
            return Val(self._emit("div", x.node, y.node), s)
        xm = self._mat_scale(x)
        ym = self._mat_scale(y)
        return Val(self._emit("div", xm.node, ym.node), Fraction(1))

    def sq(self, x: Val) -> Val:
        return self.mul(x, x)

    def inv(self, x: Val) -> Val:
        return self.div(self.c(1), x)

    def sum_list(self, xs: list[Val]) -> Val:
        nz = [x for x in xs if x.scale != 0]
        if not nz:
            return self.c(0)
        groups: dict[Fraction, list[Val]] = {}
        order: list[Fraction] = []
        for x in nz:
            k = abs(x.scale) if x.node is not None else Fraction(0)
            if k not in groups:
                groups[k] = []
                order.append(k)
            groups[k].append(x)
        partials = []
        for k in order:
            acc = groups[k][0]
            for item in groups[k][1:]:
                acc = self.add(acc, item)
            partials.append(acc)
        acc = partials[0]
        for item in partials[1:]:
            acc = self.add(acc, item)
        return acc

    # --- Complex helpers: tuples (re: Val, im: Val) ---
    def c0(self) -> tuple[Val, Val]:
        return (self.c(0), self.c(0))

    def c1(self) -> tuple[Val, Val]:
        return (self.c(1), self.c(0))

    def cadd(self, a: tuple[Val, Val], b: tuple[Val, Val]) -> tuple[Val, Val]:
        return (self.add(a[0], b[0]), self.add(a[1], b[1]))

    def csub(self, a: tuple[Val, Val], b: tuple[Val, Val]) -> tuple[Val, Val]:
        return (self.sub(a[0], b[0]), self.sub(a[1], b[1]))

    def cneg(self, a: tuple[Val, Val]) -> tuple[Val, Val]:
        return (self.neg(a[0]), self.neg(a[1]))

    def conj(self, a: tuple[Val, Val]) -> tuple[Val, Val]:
        return (a[0], self.neg(a[1]))

    def cscale(self, a: tuple[Val, Val], s: Val) -> tuple[Val, Val]:
        return (self.mul(a[0], s), self.mul(a[1], s))

    def cnorm2(self, a: tuple[Val, Val]) -> Val:
        return self.add(self.sq(a[0]), self.sq(a[1]))

    def cmul(self, a: tuple[Val, Val], b: tuple[Val, Val]) -> tuple[Val, Val]:
        ar, ai = a
        br, bi = b
        if ai.scale == 0:
            return self.cscale(b, ar)
        if bi.scale == 0:
            return self.cscale(a, br)
        if ar.scale == 0:
            return (self.neg(self.mul(ai, bi)), self.mul(ai, br))
        if br.scale == 0:
            return (self.neg(self.mul(ai, bi)), self.mul(ar, bi))
        re = self.sub(self.mul(ar, br), self.mul(ai, bi))
        im = self.add(self.mul(ar, bi), self.mul(ai, br))
        return (re, im)

    def dump(self, root: Val) -> tuple[str, int, dict[str, int]]:
        root_m = self._mat_scale(root)
        assert root_m.node is not None, "Output cannot be a pure constant"
        root_name = root_m.node
        live: set[str] = set()
        stack = [root_name]
        while stack:
            v = stack.pop()
            if v in live or v not in self.defs:
                continue
            live.add(v)
            _, a, b = self.defs[v]
            if a in self.defs:
                stack.append(a)
            if b is not None and b in self.defs:
                stack.append(b)
        live_ops = [op for op in self.ops if op[0] in live]
        remap: dict[str, str] = {}
        out_lines: list[str] = []
        stage_counts: dict[str, int] = {}
        for i, (dst, op, a, b) in enumerate(live_ops, 1):
            new_dst = f"v{i}"
            remap[dst] = new_dst
            ra = remap.get(a, a)
            if b is None:
                out_lines.append(f"{new_dst} = {op} {ra}")
            else:
                rb = remap.get(b, b)
                out_lines.append(f"{new_dst} = {op} {ra} {rb}")
            st = self._stage_of_var.get(dst, "other")
            stage_counts[st] = stage_counts.get(st, 0) + 1
        out_lines.append(f"return {remap.get(root_name, root_name)}")
        return "\n".join(out_lines) + "\n", len(live_ops), stage_counts


def norm_val(g: SLP2, v: Val) -> Val:
    """Materialize any non-unit positive scale once so downstream consumers avoid duplicate scales."""
    if v.node is None or abs(v.scale) == 1 or v.scale == 0:
        return v
    if v.scale < 0:
        return g.neg(g._mat_scale(g.neg(v)))
    return g._mat_scale(v)


def cmul_and_conj(g: SLP2, a: tuple[Val, Val], b: tuple[Val, Val]):
    """Compute both a*b and a*conj(b) in 8 real ops total (4 muls + 4 adds/subs)."""
    p_rr = g.mul(a[0], b[0])
    p_ii = g.mul(a[1], b[1])
    p_ri = g.mul(a[0], b[1])
    p_ir = g.mul(a[1], b[0])
    ab = (g.sub(p_rr, p_ii), g.add(p_ri, p_ir))
    abc = (g.add(p_rr, p_ii), g.sub(p_ir, p_ri))
    return ab, abc
