#!/usr/bin/env python3
"""
Independent SymPy + NumPy cross-check for Physics Commons PC-4935.

Shares no code with verify.py. Independently checks:
1. Grobner-basis ideal intersections \bigcap_a p_a over Q[x,y,z] and GF(2)[x,y,z]
   against the stabilizer generators in submission/certificate.json.
2. Stacked Kagome (M4_SK) complementary maximal minors, regular pair (F, G),
   Step 3 identity, and Step 4 normal-form relations in SymPy.
3. Independent SymPy verification of Delta_{Z,X}, planon witnesses, omega * pi == 0,
   and all 58 2D-disc ribbon-endpoint decompositions (rejecting doubled discs & mutated Deltas).
4. Explicit finite-torus (Z_L)^3 CSS parity-check matrices (H_X, H_Z) and parsed
   torus_gsd_formula from submission/certificate.json over F_p (p = 2, 3, 5; L = 2, 3, 4).
5. General rectangular finite-torus GSD formula for M_{3,idx D} across 536 prime and
   composite n cases (including n in {5, 8, 9, 12} and (6,6,6), D=6) plus M3_idx2_perp
   composite-n cubic torus checks.
6. Exact GL_3(Q) invariance, disjointness of projective cross-ratio sets over 50
   random GL_3 matrices, and ordered projective-frame counts for (A4, B4') and (A5, B5).
"""

from __future__ import annotations

import ast
import itertools
import json
import math
import os
import random
import re
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import sympy as sp
from sympy import Matrix, expand, groebner, symbols


def intersect_q(I1, I2, x, y, z, t_elim):
    polys = [t_elim * p for p in I1] + [(1 - t_elim) * q for q in I2]
    G = groebner(polys, t_elim, x, y, z, order="lex", domain="QQ")
    return [p.as_expr() for p in G.polys if t_elim not in p.free_symbols]


def intersect_gf2(I1, I2, x, y, z, t_elim):
    polys = [t_elim * p for p in I1] + [(1 - t_elim) * q for q in I2]
    G = groebner(polys, t_elim, x, y, z, order="lex", domain="GF(2)")
    return [p.as_expr() for p in G.polys if t_elim not in p.free_symbols]


def json_poly_to_poly_in_ring(terms, x, y, z):
    if not terms:
        return sp.Integer(0)
    min_dx = min(0, *(int(t[0]) for t in terms))
    min_dy = min(0, *(int(t[1]) for t in terms))
    min_dz = min(0, *(int(t[2]) for t in terms))
    expr = sp.Integer(0)
    for dx, dy, dz, c in terms:
        expr += int(c) * (x ** (dx - min_dx)) * (y ** (dy - min_dy)) * (z ** (dz - min_dz))
    return expand(expr)


def json_poly_to_laurent(terms, x, y, z):
    expr = sp.Integer(0)
    for dx, dy, dz, c in terms:
        expr += int(c) * (x ** int(dx)) * (y ** int(dy)) * (z ** int(dz))
    return expand(expr)


def check_grobner_ideals(cert: dict) -> None:
    x, y, z, t_elim = symbols("x y z _telim")
    ideal_specs = [
        ("M3_idx1", [[y - 1, z - 1], [x - y, z - 1], [x - 1, y - 1]]),
        ("M3_idx2", [[y - 1, z - 1], [x**2 - y, z - 1], [x - 1, y - 1]]),
        ("M3_idx3", [[y - 1, z - 1], [x**3 - y, z - 1], [x - 1, y - 1]]),
        ("M3_idx4", [[y - 1, z - 1], [x**4 - y, z - 1], [x - 1, y - 1]]),
        ("M3_idx2_perp", [[x - y, z - 1], [x * y - 1, z - 1], [x - 1, y - 1]]),
        ("M3_vert_line", [[y - 1, z - 1], [x - 1, z - 1], [x - y, z - 1]]),
        ("M4_vert", [[y - 1, z - 1], [x - 1, z - 1], [x - 1, y - 1], [x - y, y - z]]),
    ]

    for mid, planes in ideal_specs:
        cur_q = planes[0]
        for pl in planes[1:]:
            cur_q = intersect_q(cur_q, pl, x, y, z, t_elim)
        gb_q_true = groebner(cur_q, x, y, z, order="grevlex", domain="QQ")

        gens_poly = [json_poly_to_poly_in_ring(row[0], x, y, z) for row in cert["models"][mid]["sigma_X"]]
        gb_q_cert = groebner(gens_poly, x, y, z, order="grevlex", domain="QQ")

        for g in cur_q:
            assert gb_q_cert.reduce(g)[1] == 0, f"{mid}: true ideal element {g} not in cert (QQ)"
        for g in gens_poly:
            assert gb_q_true.reduce(g)[1] == 0, f"{mid}: cert element {g} not in true ideal (QQ)"

        cur_2 = planes[0]
        for pl in planes[1:]:
            cur_2 = intersect_gf2(cur_2, pl, x, y, z, t_elim)
        gb_2_true = groebner(cur_2, x, y, z, order="grevlex", domain="GF(2)")
        gb_2_cert = groebner(gens_poly, x, y, z, order="grevlex", domain="GF(2)")
        for g in cur_2:
            assert gb_2_cert.reduce(g)[1] == 0, f"{mid}: true ideal element {g} not in cert (GF(2))"
        for g in gens_poly:
            assert gb_2_true.reduce(g)[1] == 0, f"{mid}: cert element {g} not in true ideal (GF(2))"

        print(f"[PASS] Grobner ideal match (QQ & GF(2)): {mid:<12} ({len(gens_poly)} generators)")


def check_sk_sympy(cert: dict) -> None:
    x, y, z = symbols("x y z")
    sk = cert["models"]["M4_SK"]
    C_SK = Matrix([[json_poly_to_laurent(cell, x, y, z) for cell in row] for row in sk["sigma_X"]]).T
    S_SK = Matrix([[json_poly_to_laurent(cell, x, y, z) for cell in row] for row in sk["eps_Z"]])
    assert expand(C_SK * S_SK.T) == Matrix.zeros(3, 6)

    cols = list(range(9))
    for I in itertools.combinations(cols, 3):
        J = [c for c in cols if c not in I]
        mC = expand(C_SK[:, list(I)].det())
        mS = expand(S_SK[:, J].det())
        assert expand(mC - ((-1) ** (1 + sum(I))) * mS) == 0

    F = expand((x - 1) * (y - 1) * (x - y))
    G = expand((1 - z) ** 3 * ((x - 1) + (y - 1) ** 2))
    assert expand(C_SK[:, [0, 1, 2]].det() + F) == 0
    assert expand(S_SK[:, [3, 4, 5, 6, 7, 8]].det() + F) == 0
    m345 = expand(C_SK[:, [3, 4, 5]].det())
    m347 = expand(C_SK[:, [3, 4, 7]].det())
    assert expand(-m345 - (y - 1) * m347 - G) == 0
    assert expand(G.subs(x, 1) - (1 - z) ** 3 * (y - 1) ** 2) == 0
    assert expand(G.subs(y, 1) - (1 - z) ** 3 * (x - 1)) == 0
    assert expand(G.subs(x, y) - (1 - z) ** 3 * y * (y - 1)) == 0

    # Step 3 identity and Step 4 normal-form identities
    u2 = expand(C_SK[:, 2] - C_SK[:, 1])
    u3 = expand(C_SK[:, 0] - C_SK[:, 2])
    assert expand(u3 - (x - 1) * u2 - (x - 1) * Matrix([x, y - x - 1, 0])) == Matrix.zeros(3, 1)
    assert expand(S_SK[:, 5] + S_SK[:, 6]) == Matrix([y - 1, 0, 0, 0, 0, 0])
    assert expand(-(S_SK[:, 7] + x * S_SK[:, 8])) == Matrix([0, 0, 0, 0, x - 1, 0])
    assert expand(-(S_SK[:, 3] + y * S_SK[:, 4])) == Matrix([0, 0, 0, x - y, 0, 0])
    assert expand(S_SK[:, 0] + (1 - z) * S_SK[:, 8]) == Matrix([1 - z, 0, 0, 0, -(1 - z), 0])
    assert expand(S_SK[:, 1] + (1 - z) * S_SK[:, 6]) == Matrix([-(1 - z), 0, 0, 1 - z, 0, 0])
    assert expand(S_SK[:, 2] - (1 - z) * S_SK[:, 4]) == Matrix([0, 0, 0, -(1 - z), 1 - z, 0])
    print("[PASS] SymPy M4_SK complementary minors (84/84), regular pair (F,G), Step 3 & Step 4 identities.")


def check_discs_and_deltas_sympy(cert: dict) -> None:
    """
    Independently verify Delta_{Z,X} planon witnesses and all 58 2D-disc ribbon-endpoint
    decompositions via SymPy Laurent polynomials (catches mutated Deltas & doubled discs).
    """
    x, y, z, t = symbols("x y z t")

    def dot(a, b):
        return sum(i * j for i, j in zip(a, b))

    def det(u, v, w):
        return sum(u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]) for i in range(3))

    def clean(items):
        d = defaultdict(int)
        for k, v in items:
            d[k] += v
        return {k: v for k, v in d.items() if v}

    def shift(k, i, l):
        return tuple(val + (l if j == i else 0) for j, val in enumerate(k))

    def div_axis(f, i):
        q = clean((shift(k, i, l - k[i]), v * (1 if k[i] > 0 else -1))
                  for k, v in f.items() for l in range(min(0, k[i]), max(0, k[i])))
        return q, clean((shift(k, i, -k[i]), v) for k, v in f.items())

    def apply_mat(M, vec):
        return [
            clean((tuple(a + b for a, b in zip(i, j)), f * g)
                  for h, l in zip(row, vec, strict=True)
                  for i, f in h.items() for j, g in l.items())
            for row in M
        ]

    total_discs = 0
    for mid, m in cert["models"].items():
        # 1. SymPy check of planon witnesses against Delta_{Z,X}
        for sector in ("Z", "X"):
            deltas_sp = [expand(sum(int(c) * t**int(pw) for pw, c in dl)) for dl in m[f"Delta_{sector}"]]
            weights = m[f"pi_{sector}_weights"]
            for a, raw_w in enumerate(m[f"planon_witnesses_{sector}"]):
                w_exprs = [json_poly_to_laurent(poly, x, y, z) for poly in raw_w]
                for b in range(m["k"]):
                    nb = m["normals"][b]
                    subs_map = {x: t**nb[0], y: t**nb[1], z: t**nb[2]}
                    img_b = sp.Integer(0)
                    for r, w_raw in enumerate(weights[b]):
                        w_t = sum(int(c) * t**int(pw) for pw, c in w_raw)
                        img_b += w_t * expand(w_exprs[r].subs(subs_map))
                    img_b = expand(img_b)
                    if b != a:
                        assert img_b == 0, f"{mid} {sector} witness {a} nonzero in {b}: {img_b}"
                    else:
                        assert img_b != 0
                        # Check img_b == +/- t^s * deltas_sp[a] as Laurent polynomials
                        def laurent_to_poly0(expr):
                            terms_d = expr.as_coefficients_dict()
                            min_p = min(
                                (k.as_base_exp()[1] if k != 1 else 0)
                                for k in terms_d.keys()
                            )
                            shifted = expand(expr * (t ** (-min_p)))
                            return sp.Poly(shifted, t, domain="ZZ")

                        p_img = laurent_to_poly0(img_b)
                        p_del = laurent_to_poly0(deltas_sp[a])
                        q_poly, r_poly = sp.div(p_img, p_del, domain="ZZ")
                        assert r_poly == 0, f"{mid} {sector} witness {a} not divisible by Delta: {img_b} vs {deltas_sp[a]}"
                        terms = q_poly.terms()
                        assert len(terms) == 1 and abs(terms[0][1]) == 1, (
                            f"{mid} {sector} witness {a} quotient not unit monomial: {q_poly}"
                        )

        # 2. Ribbon-endpoint decomposition check across all 2*k discs
        for a in range(m["k"]):
            ends = {}
            for s in ("X", "Z"):
                o = "X" if s == "Z" else "Z"
                D = m[f"disc_generators_{s}"][a]
                n = m["normals"][a]
                u, v = D["u"], D["v"]
                w = next(i for i in itertools.product(range(-1, 2), repeat=3) if dot(i, n) == 1)
                h = det(u, v, w)
                assert abs(h) == 1 and dot(n, u) == dot(n, v) == 0

                def poly(p):
                    return clean(((h * det(i, v, w), h * det(u, i, w), dot(i, n)), c) for *i, c in p)

                wt = [poly(p) for p in D["stabilizer_weights"]]
                assert [clean((-k[2], v) for k, v in f.items()) for f in wt] == [
                    dict(r) for r in m[f"pi_{s}_weights"][a]
                ]
                A, B = [], []
                sig_M = [[poly(p) for p in row] for row in m[f"sigma_{s}"]]
                for f in apply_mat(sig_M, wt):
                    xa, g = div_axis(f, 0)
                    yb, rem = div_axis(g, 1)
                    assert not rem
                    A.append(xa)
                    B.append(yb)
                E = [[poly(p) for p in row] for row in m[f"eps_{o}"]]
                q = []
                for xa, yb in zip(apply_mat(E, A), apply_mat(E, B), strict=True):
                    p_rem, r_rem = div_axis(xa, 1)
                    l_rem, t_rem = div_axis(yb, 0)
                    assert not r_rem and not t_rem and p_rem == {k: -j for k, j in l_rem.items()}
                    q.append(p_rem)
                ans = None
                for i, b_n in enumerate(m["normals"]):
                    vec = [dot(d, b_n) for d in (u, v, w)]
                    wt_o = m[f"pi_{o}_weights"][i]
                    out = clean((dot(k, vec) + j, cq * cw)
                                for pl, p_list in zip(q, wt_o, strict=True)
                                for k, cq in pl.items() for j, cw in p_list)
                    if i != a:
                        assert not out
                    else:
                        ans = out
                assert ans
                delta = dict(m[f"Delta_{o}"][a])
                l_sh = min(ans) - min(delta)
                assert any({k + l_sh: c * r for k, c in delta.items()} == ans for r in (1, -1))
                ends[s] = ans
                total_discs += 1
            assert ends["X"] == {-k: v for k, v in ends["Z"].items()}
    assert total_discs == 58
    print(f"[PASS] SymPy planon-witness & 58/58 disc ribbon-endpoint verification passed.")


def gf_rank(A: np.ndarray, p: int) -> int:
    M = (A % p).astype(np.int64, copy=True)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r, c:] = (M[r, c:] * inv) % p
        if r + 1 < rows:
            fac = M[r + 1 :, c]
            sub_nz = np.flatnonzero(fac)
            if sub_nz.size > 0:
                idx = r + 1 + sub_nz
                M[idx, c:] = (M[idx, c:] - np.outer(fac[sub_nz], M[r, c:])) % p
        r += 1
    return r


def build_torus_matrices_from_cert(mdata: dict, L: int, p: int):
    N = L ** 3
    sZ = mdata["sigma_Z"]
    sX = mdata["sigma_X"]
    n_P = len(sZ)
    n_GZ = len(sZ[0])
    n_GX = len(sX[0])

    def mat_to_torus(s_mat, n_stab):
        H = np.zeros((n_stab * N, n_P * N), dtype=np.int64)
        for q_idx in range(n_P):
            for s_idx in range(n_stab):
                terms = s_mat[q_idx][s_idx]
                if not terms:
                    continue
                for ix in range(L):
                    for iy in range(L):
                        for iz in range(L):
                            ri = s_idx * N + (ix * L * L + iy * L + iz)
                            for dx, dy, dz, coeff in terms:
                                ci = q_idx * N + (((ix + dx) % L) * L * L + ((iy + dy) % L) * L + ((iz + dz) % L))
                                H[ri, ci] = (H[ri, ci] + coeff) % p
        return H

    H_Z = mat_to_torus(sZ, n_GZ)
    H_X = mat_to_torus(sX, n_GX)
    assert np.all((H_X @ H_Z.T) % p == 0), "Finite torus CSS commutativity H_X H_Z^T == 0 failed"
    return H_X, H_Z, n_P * N


def build_planar_symmetry_torus(mid: str, mdata: dict, L: int) -> np.ndarray:
    N = L ** 3
    rows = []
    if mid == "M4_SK":
        for stack in range(4):
            for m in range(L):
                row = np.zeros(3 * N, dtype=np.int64)
                for i in range(L):
                    for j in range(L):
                        for l in range(L):
                            for alpha, sh in enumerate((-1, 0, 1)):
                                coord = (i, j, (i + j + sh) % L, l)[stack]
                                if coord == m:
                                    row[((i * L + j) * L + l) * 3 + alpha] = 1
                rows.append(row)
    else:
        normals = mdata["normals"]
        for vx, vy, vz in normals:
            for m in range(L):
                row = np.zeros(N, dtype=np.int64)
                for ix in range(L):
                    for iy in range(L):
                        for iz in range(L):
                            if (vx * ix + vy * iy + vz * iz - m) % L == 0:
                                row[ix * L * L + iy * L + iz] = 1
                rows.append(row)
    return np.array(rows, dtype=np.int64)


def _eval_int_ast(node: ast.AST, env: dict[str, int]) -> int:
    if isinstance(node, ast.Expression):
        return _eval_int_ast(node.body, env)
    if isinstance(node, ast.Constant) and isinstance(node.value, int):
        return int(node.value)
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        val = _eval_int_ast(node.operand, env)
        return val if isinstance(node.op, ast.UAdd) else -val
    if isinstance(node, ast.BinOp):
        left = _eval_int_ast(node.left, env)
        right = _eval_int_ast(node.right, env)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.FloorDiv):
            return left // right
        if isinstance(node.op, ast.Mod):
            return left % right
        if isinstance(node.op, ast.Pow):
            return left ** right
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "gcd" and len(node.args) == 2:
        return math.gcd(_eval_int_ast(node.args[0], env), _eval_int_ast(node.args[1], env))
    raise AssertionError(f"Unsupported AST in torus_gsd_formula: {ast.dump(node)}")


def _eval_cond(cond: str, env: dict[str, int]) -> bool:
    parts = [c.strip() for c in re.split(r"\s+\band\b\s+", cond)]
    if len(parts) > 1:
        return all(_eval_cond(part, env) for part in parts)
    parts_or = [c.strip() for c in re.split(r"\s+\bor\b\s+", cond)]
    if len(parts_or) > 1:
        return any(_eval_cond(part, env) for part in parts_or)

    m = re.fullmatch(r"(.+?)\s+does not divide\s+(.+)", cond)
    if m:
        a = _eval_int_ast(ast.parse(m.group(1), mode="eval"), env)
        b = _eval_int_ast(ast.parse(m.group(2), mode="eval"), env)
        return (b % a) != 0
    m = re.fullmatch(r"(.+?)\s+divides\s+(.+)", cond)
    if m:
        a = _eval_int_ast(ast.parse(m.group(1), mode="eval"), env)
        b = _eval_int_ast(ast.parse(m.group(2), mode="eval"), env)
        return (b % a) == 0
    m = re.fullmatch(r"(.+?)\s+is a nontrivial p-power", cond)
    if m:
        g = _eval_int_ast(ast.parse(m.group(1), mode="eval"), env)
        p = env["p"]
        if g <= 1 or g % p != 0:
            return False
        while g % p == 0:
            g //= p
        return g == 1
    if re.fullmatch(r"L\s+odd", cond):
        return (env["L"] % 2) == 1
    if re.fullmatch(r"L\s+even", cond):
        return (env["L"] % 2) == 0
    m = re.fullmatch(r"(.+?)\s*(!=|=)\s*(.+)", cond)
    if m:
        a = _eval_int_ast(ast.parse(m.group(1), mode="eval"), env)
        b = _eval_int_ast(ast.parse(m.group(3), mode="eval"), env)
        return (a != b) if m.group(2) == "!=" else (a == b)
    raise AssertionError(f"Unrecognized torus_gsd_formula condition: {cond!r}")


def parse_torus_gsd_formula(formula: str, L: int, p: int) -> int:
    assert isinstance(formula, str) and formula.strip()
    env = {"L": L, "p": p}
    clauses = [c.strip() for c in formula.split(";") if c.strip()]
    if len(clauses) == 1 and "when" not in clauses[0]:
        return _eval_int_ast(ast.parse(clauses[0], mode="eval"), env)
    matched = []
    for cl in clauses:
        assert "when" in cl
        expr_s, cond_s = cl.split("when", 1)
        if _eval_cond(cond_s.strip(), env):
            matched.append(_eval_int_ast(ast.parse(expr_s.strip(), mode="eval"), env))
    assert len(matched) == 1, f"Formula {formula!r} matched {len(matched)} clauses at L={L}, p={p}"
    return matched[0]


def check_finite_tori(cert: dict) -> None:
    check_models = [
        "M4_SK",
        "M3_idx1",
        "M3_idx2",
        "M3_idx3",
        "M3_idx4",
        "M3_idx5",
        "M3_idx2_perp",
        "M4_vert",
        "M3_vert_line",
    ]
    for mid in check_models:
        mdata = cert["models"][mid]
        summary = []
        for p in (2, 3, 5):
            for L in (2, 3, 4):
                H_X, H_Z, n_qudits = build_torus_matrices_from_cert(mdata, L, p)
                rkX = gf_rank(H_X, p)
                rkZ = gf_rank(H_Z, p)
                gsd = n_qudits - rkX - rkZ
                exp_gsd = parse_torus_gsd_formula(mdata["torus_gsd_formula"], L, p)
                assert gsd == exp_gsd, f"{mid} p={p} L={L}: got log_p(GSD)={gsd}, parsed formula={exp_gsd}"

                H_sym = build_planar_symmetry_torus(mid, mdata, L)
                rk_sym = gf_rank(H_sym, p)
                n_matter = H_sym.shape[1]
                if mid in ("M3_idx1", "M3_idx2", "M3_idx3", "M3_idx4", "M3_idx5") and math.gcd(L, p) == 1:
                    D = int(mid.replace("M3_idx", ""))
                    if math.gcd(D, L) == 1:
                        assert rkX == n_matter - rk_sym, f"{mid} p={p} L={L}: rkX={rkX} != {n_matter - rk_sym}"
                elif mid == "M4_SK" and L >= 2:
                    assert rkX == 3 * (L**3) - (4 * L - 2), f"M4_SK rkX={rkX} vs {3*(L**3) - (4*L - 2)}"
                summary.append(f"p{p}L{L}={gsd}")
        print(f"[PASS] Finite-torus CSS GSD (p=2,3,5; L=2,3,4; parsed formula): {mid:<12} -> " + " ".join(summary))


def check_rectangular_torus_gsd() -> None:
    """
    Verify #1986's rectangular torus GSD formula for M_{3,idx D} across 536 prime & composite n
    cases (including n in {5, 8, 9, 12} and (6,6,6), D=6) plus M3_idx2_perp composite-n checks.
    """
    def maps_idxD(X: int, Y: int, Z: int, D: int):
        n = X * Y * Z
        I = np.eye(n, dtype=np.int64)
        x, y, z = [np.roll(I.reshape(X, Y, Z, n), 1, axis=i).reshape(n, n) for i in range(3)]
        a, b, c = x - I, y - I, z - I
        t = I.copy()
        s = 0 * I
        for _ in range(D):
            s += t
            t = np.roll(t.reshape(X, Y, Z, n), 1, axis=0).reshape(n, n)
        g = np.vstack([b @ (y - t), a @ c, b @ c])
        m = np.block([[0 * I, c], [b, b @ s], [-a, -b]])
        assert not (np.hstack(np.split(g, 3)) @ m).any()
        return g.T, m.T

    def coker_size_prime_power(A: np.ndarray, p: int, e: int) -> int:
        q = p ** e
        M = (A % q).astype(np.int64, copy=True)
        while M.size and e:
            i, j = np.nonzero(M % p)
            if not len(i):
                return (p ** M.shape[0]) * coker_size_prime_power(M // p, p, e - 1)
            r, c = int(i[0]), int(j[0])
            M[[0, r]] = M[[r, 0]]
            M[:, [0, c]] = M[:, [c, 0]]
            inv = pow(int(M[0, 0]), -1, q)
            M = (M[1:, 1:] - (M[1:, :1] * inv) @ M[:1, 1:]) % q
        return q ** M.shape[0]

    def pred_idxD(X: int, Y: int, Z: int, D: int, n: int):
        h = math.gcd(D, X)
        r = math.gcd(Y, X // h)
        d = math.gcd(n, Y // r)
        m = X + Z + h * (r - 1)
        return n ** (m - 1) * d ** h, n ** m * d ** (h - 1)

    tests = list(itertools.product(range(1, 5), range(1, 5), [1, 2], [1, 2, 3, 5]))
    tests += [(6, 6, 2, 6), (8, 6, 2, 4), (6, 6, 6, 6), (3, 9, 1, 7), (4, 8, 1, 12), (2, 3, 4, 2)]
    checked = 0
    for case in tests:
        A, B = maps_idxD(*case)
        for factors in [[(2, 3)], [(3, 2)], [(2, 2), (3, 1)], [(5, 1)]]:
            n = math.prod(p ** e for p, e in factors)
            ans = tuple(math.prod(coker_size_prime_power(M, p, e) for p, e in factors) for M in (A, B))
            pred = pred_idxD(*case, n)
            assert ans == pred, f"Mismatch at {case}, n={n}: got={ans}, pred={pred}"
            checked += 1
            if case == (6, 6, 6, 6):
                print(f"[PASS] Rectangular torus (6,6,6), D=6, n={n}: cokers={ans}, GSD={ans[0]*ans[1]}")

    # Also verify M3_idx2_perp on cubic (L,L,L) for composite n in {4, 6, 9}
    for L in (2, 3, 4, 6):
        n_cells = L ** 3
        I = np.eye(n_cells, dtype=np.int64)
        x, y, z = [np.roll(I.reshape(L, L, L, n_cells), 1, axis=i).reshape(n_cells, n_cells) for i in range(3)]
        a, b, c = x - I, y - I, z - I
        g = np.vstack([(x - y) @ (x @ y - I), a @ c, b @ c])
        m_mat = np.block([[0 * I, c], [b, -y @ a - (I - y) @ b], [-a, b]])
        assert not (np.hstack(np.split(g, 3)) @ m_mat).any()
        for factors in [[(2, 2)], [(3, 2)], [(2, 1), (3, 1)]]:
            n = math.prod(p ** e for p, e in factors)
            ans = tuple(math.prod(coker_size_prime_power(M, p, e) for p, e in factors) for M in (g.T, m_mat.T))
            g_val = math.gcd(2, L)
            d_val = math.gcd(n, g_val)
            exp = (n ** (3 * L - g_val - 1) * d_val ** g_val, n ** (3 * L - g_val) * d_val ** (g_val - 1))
            assert ans == exp, f"M3_idx2_perp L={L}, n={n}: {ans} != {exp}"

    print(f"[PASS] Rectangular torus GSD verified across {checked} prime & composite M3_idxD cases (+ M3_idx2_perp n=4,6,9).")


def check_gl3_cross_ratios_and_frames(cert: dict) -> None:
    rng = random.Random(20261213)
    k4 = cert["cross_ratio_witnesses"]["k4_coaxial"]
    k5 = cert["cross_ratio_witnesses"]["k5_general"]
    A5 = k5["A5"]
    B5 = k5["B5"]

    def det3(u, v, w):
        return (
            u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0])
        )

    def cr_set(pts):
        s = set()
        for p in range(5):
            others = [i for i in range(5) if i != p]
            for a, b, c, d in itertools.permutations(others, 4):
                num = det3(pts[p], pts[a], pts[c]) * det3(pts[p], pts[b], pts[d])
                den = det3(pts[p], pts[a], pts[d]) * det3(pts[p], pts[b], pts[c])
                s.add(Fraction(num, den))
        return s

    base_A = cr_set(A5)
    base_B = cr_set(B5)
    assert base_A & base_B == set()

    tested = 0
    while tested < 50:
        M = [[rng.randint(-5, 5) for _ in range(3)] for _ in range(3)]
        if det3(M[0], M[1], M[2]) == 0:
            continue
        tA = [[sum(M[r][c] * v[c] for c in range(3)) for r in range(3)] for v in A5]
        tB = [[sum(M[r][c] * v[c] for c in range(3)) for r in range(3)] for v in B5]
        sA = cr_set(tA)
        sB = cr_set(tB)
        assert sA == base_A and sB == base_B and (sA & sB == set())
        tested += 1

    # Ordered projective-frame counts (#1986)
    def det_n(mat):
        if not mat:
            return 1
        return sum(((-1) ** j) * t * det_n([r[:j] + r[j + 1 :] for r in mat[1:]]) for j, t in enumerate(mat[0]))

    def frame_last(pts):
        d = len(pts[0])
        basis = pts[:d]
        assert det_n(basis) != 0
        def coords(v):
            return [det_n(basis[:j] + [v] + basis[j + 1 :]) for j in range(d)]
        u = coords(pts[d])
        assert all(u)
        p = [Fraction(x_i, y_i) for x_i, y_i in zip(coords(pts[d + 1]), u)]
        return tuple(val / p[0] for val in p)

    def frame_matches(L, R):
        tL = frame_last(L)
        return sum(tL == frame_last(list(c)) for c in itertools.permutations(R))

    A4_2d = [v[:2] for v in k4["A4"]]
    B4_2d = [v[:2] for v in k4["B4_prime"]]
    c4_lr = frame_matches(A4_2d, B4_2d)
    c4_ll = frame_matches(A4_2d, A4_2d)
    c4_rr = frame_matches(B4_2d, B4_2d)
    assert c4_lr == 0 and (c4_ll, c4_rr) == (8, 4)

    c5_lr = frame_matches(A5, B5)
    c5_ll = frame_matches(A5, A5)
    c5_rr = frame_matches(B5, B5)
    assert c5_lr == 0 and (c5_ll, c5_rr) == (2, 1)

    print(
        f"[PASS] GL_3(Q) invariance ({tested} matrices) + ordered projective-frame counts: "
        f"k=4 ({c4_lr}/24, self=({c4_ll},{c4_rr})), k=5 ({c5_lr}/120, self=({c5_ll},{c5_rr}))."
    )


def main() -> None:
    t0 = time.monotonic()
    root = Path(__file__).resolve().parent
    cert = json.loads((root / "submission" / "certificate.json").read_text(encoding="utf-8"))
    check_grobner_ideals(cert)
    check_sk_sympy(cert)
    check_discs_and_deltas_sympy(cert)
    check_finite_tori(cert)
    check_rectangular_torus_gsd()
    check_gl3_cross_ratios_and_frames(cert)
    dt = time.monotonic() - t0
    print(f"\nINDEPENDENT SYMPY + NUMPY CROSS-CHECK PASSED in {dt:.3f}s.")


if __name__ == "__main__":
    main()
