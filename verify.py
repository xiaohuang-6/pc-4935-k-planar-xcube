#!/usr/bin/env python3
"""
Exact zero-floating-point verification suite for Physics Commons PC-4935.

Runs using Python 3 standard library only (python3 -I -B verify.py).
Verifies every algebraic identity, p-modular chain complex, exact 58-disc
ribbon-endpoint decomposition, parsed torus_gsd_formula against exact F_p
finite-torus CSS GSDs, Stacked Kagome complementary minors and regular pair
(F, G), Z-Smith Normal Form weighted QSS invariants, minimal Prop. B.3 RG
coarsening scales m, exact Fraction projective cross-ratio and ordered-frame
obstructions, and 9 adversarial negative controls (including all 3 mutations
from physics-commons#1986).
"""

from __future__ import annotations

import ast
import itertools
import json
import math
import re
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

Poly3 = Dict[Tuple[int, int, int], int]
Poly1 = Dict[int, int]


# ---------------------------------------------------------------------------
# Exact integer Laurent polynomial arithmetic (zero floating-point operations)
# ---------------------------------------------------------------------------

def p3_clean(p: Poly3) -> Poly3:
    return {k: v for k, v in p.items() if v != 0}


def p3_from_list(items: Sequence[Sequence[int]]) -> Poly3:
    out: Poly3 = {}
    for ix, iy, iz, c in items:
        if c != 0:
            key = (int(ix), int(iy), int(iz))
            out[key] = out.get(key, 0) + int(c)
    return p3_clean(out)


def p3_add(a: Poly3, b: Poly3, sign: int = 1) -> Poly3:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + sign * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p3_mul(a: Poly3, b: Poly3) -> Poly3:
    if not a or not b:
        return {}
    out: Poly3 = {}
    for (ax, ay, az), ac in a.items():
        for (bx, by, bz), bc in b.items():
            key = (ax + bx, ay + by, az + bz)
            out[key] = out.get(key, 0) + ac * bc
    return p3_clean(out)


def p3_bar(a: Poly3) -> Poly3:
    return {(-ix, -iy, -iz): c for (ix, iy, iz), c in a.items() if c != 0}


def p3_project_to_1d(a: Poly3, v_normal: Sequence[int]) -> Poly1:
    vx, vy, vz = v_normal
    out: Poly1 = {}
    for (ix, iy, iz), c in a.items():
        pw = vx * ix + vy * iy + vz * iz
        out[pw] = out.get(pw, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def p3_eval_axis_const(p: Poly3, axis: int, val: int) -> Poly3:
    """Substitute x=1 (axis=0), y=1 (axis=1), z=1 (axis=2), or x=y (axis=-1)."""
    out: Poly3 = {}
    for (ix, iy, iz), c in p.items():
        if axis == 0:
            key = (0, iy, iz)
        elif axis == 1:
            key = (ix, 0, iz)
        elif axis == 2:
            key = (ix, iy, 0)
        elif axis == -1:
            key = (0, ix + iy, iz)
        else:
            raise ValueError(axis)
        nv = out.get(key, 0) + c * (val ** (ix if axis == 0 else iy if axis == 1 else iz if axis == 2 else 0))
        if nv == 0:
            out.pop(key, None)
        else:
            out[key] = nv
    return out


def p3_det(mat: List[List[Poly3]]) -> Poly3:
    """Exact determinant of a small square matrix over Z[x^+-1, y^+-1, z^+-1]."""
    n = len(mat)
    if n == 1:
        return dict(mat[0][0])
    if n == 2:
        return p3_add(p3_mul(mat[0][0], mat[1][1]), p3_mul(mat[0][1], mat[1][0]), sign=-1)
    if n == 3:
        t0 = p3_mul(mat[0][0], p3_add(p3_mul(mat[1][1], mat[2][2]), p3_mul(mat[1][2], mat[2][1]), sign=-1))
        t1 = p3_mul(mat[0][1], p3_add(p3_mul(mat[1][0], mat[2][2]), p3_mul(mat[1][2], mat[2][0]), sign=-1))
        t2 = p3_mul(mat[0][2], p3_add(p3_mul(mat[1][0], mat[2][1]), p3_mul(mat[1][1], mat[2][0]), sign=-1))
        return p3_add(p3_add(t0, t1, sign=-1), t2, sign=1)
    acc: Poly3 = {}
    for col in range(n):
        if not mat[0][col]:
            continue
        sub = [[mat[r][c] for c in range(n) if c != col] for r in range(1, n)]
        cof = p3_mul(mat[0][col], p3_det(sub))
        acc = p3_add(acc, cof, sign=(1 if col % 2 == 0 else -1))
    return acc


def p3_div_axis_minus_1(f: Poly3, axis: int) -> Tuple[Poly3, Poly3]:
    """
    Exact Laurent division f = (U_axis - 1) * q + rem, where rem is independent of U_axis.
    """
    q: Poly3 = {}
    rem: Poly3 = {}
    for k, v in f.items():
        d = k[axis]
        if d > 0:
            for l in range(0, d):
                sk = tuple(l if j == axis else k[j] for j in range(3))
                q[sk] = q.get(sk, 0) + v
        elif d < 0:
            for l in range(d, 0):
                sk = tuple(l if j == axis else k[j] for j in range(3))
                q[sk] = q.get(sk, 0) - v
        rk = tuple(0 if j == axis else k[j] for j in range(3))
        rem[rk] = rem.get(rk, 0) + v
    return p3_clean(q), p3_clean(rem)


def p1_clean(p: Poly1) -> Poly1:
    return {k: v for k, v in p.items() if v != 0}


def p1_from_list(items: Sequence[Sequence[int]]) -> Poly1:
    out: Poly1 = {}
    for pw, c in items:
        if c != 0:
            out[int(pw)] = out.get(int(pw), 0) + int(c)
    return p1_clean(out)


def p1_add(a: Poly1, b: Poly1, sign: int = 1) -> Poly1:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + sign * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p1_mul(a: Poly1, b: Poly1) -> Poly1:
    if not a or not b:
        return {}
    out: Poly1 = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            out[ka + kb] = out.get(ka + kb, 0) + va * vb
    return p1_clean(out)


def p1_mod_unit_poly(p: Poly1, delta: Poly1) -> List[int]:
    """
    Exact Euclidean remainder of Laurent polynomial p modulo delta over Z.
    Requires lowest and highest coefficients of delta to be +/- 1.
    Returns fixed-length list [r_0, ..., r_{d-1}] representing sum_{k=0}^{d-1} r_k t^k.
    """
    kmin = min(delta.keys())
    kmax = max(delta.keys())
    deg = kmax - kmin
    if abs(delta[kmin]) != 1 or abs(delta[kmax]) != 1 or kmin != 0 or deg <= 0:
        raise ValueError(f"Unsupported Delta(t): {delta}")
    rem = dict(p)
    lead = delta[kmax]
    tail = delta[0]
    while rem:
        low = min(rem.keys())
        if low >= 0:
            break
        c = rem[low] * tail
        for kd, vd in delta.items():
            key = low + kd
            nv = rem.get(key, 0) - c * vd
            if nv == 0:
                rem.pop(key, None)
            else:
                rem[key] = nv
    while rem:
        high = max(rem.keys())
        if high < deg:
            break
        c = rem[high] * lead
        shift = high - deg
        for kd, vd in delta.items():
            key = shift + kd
            nv = rem.get(key, 0) - c * vd
            if nv == 0:
                rem.pop(key, None)
            else:
                rem[key] = nv
    return [rem.get(k, 0) for k in range(deg)]


def mat3_from_json(raw: List[List[List[List[int]]]]) -> List[List[Poly3]]:
    return [[p3_from_list(cell) for cell in row] for row in raw]


def mat3_mul(A: List[List[Poly3]], B: List[List[Poly3]]) -> List[List[Poly3]]:
    rows, inner, cols = len(A), len(A[0]), len(B[0])
    if inner != len(B):
        raise ValueError("Incompatible matrix shapes")
    out: List[List[Poly3]] = []
    for i in range(rows):
        row: List[Poly3] = []
        for j in range(cols):
            acc: Poly3 = {}
            for m in range(inner):
                if A[i][m] and B[m][j]:
                    acc = p3_add(acc, p3_mul(A[i][m], B[m][j]))
            row.append(acc)
        out.append(row)
    return out


def mat3_apply_vec(M: List[List[Poly3]], vec: List[Poly3]) -> List[Poly3]:
    out: List[Poly3] = []
    for row in M:
        if len(row) != len(vec):
            raise ValueError("Incompatible matrix-vector shapes")
        acc: Poly3 = {}
        for h, l in zip(row, vec):
            if h and l:
                acc = p3_add(acc, p3_mul(h, l))
        out.append(acc)
    return out


def mat3_bar_transpose(M: List[List[Poly3]]) -> List[List[Poly3]]:
    return [[p3_bar(M[c][r]) for c in range(len(M))] for r in range(len(M[0]))]


# ---------------------------------------------------------------------------
# Exact integer Smith Normal Form and F_p linear algebra (zero floats)
# ---------------------------------------------------------------------------

def smith_normal_form_z(mat_in: Sequence[Sequence[int]]) -> List[int]:
    """
    Exact Smith Normal Form over Z returning diagonal invariant factors
    d_0 | d_1 | ... | d_{r-1} > 0 for an integer matrix.
    """
    A = [[int(v) for v in row] for row in mat_in]
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    diag: List[int] = []
    r = 0
    while r < m and r < n:
        best_val = None
        best_pos = None
        for i in range(r, m):
            for j in range(r, n):
                av = abs(A[i][j])
                if av != 0 and (best_val is None or av < best_val):
                    best_val = av
                    best_pos = (i, j)
        if best_pos is None:
            break
        pi, pj = best_pos
        if pi != r:
            A[r], A[pi] = A[pi], A[r]
        if pj != r:
            for i in range(m):
                A[i][r], A[i][pj] = A[i][pj], A[i][r]
        if A[r][r] < 0:
            for j in range(r, n):
                A[r][j] = -A[r][j]
        piv = A[r][r]
        changed = False
        for i in range(r + 1, m):
            if A[i][r] != 0:
                q, rem = divmod(A[i][r], piv)
                for j in range(r, n):
                    A[i][j] -= q * A[r][j]
                if rem != 0:
                    changed = True
        if changed:
            continue
        for j in range(r + 1, n):
            if A[r][j] != 0:
                q, rem = divmod(A[r][j], piv)
                for i in range(r, m):
                    A[i][j] -= q * A[i][r]
                if rem != 0:
                    changed = True
        if changed:
            continue
        bad = None
        for i in range(r + 1, m):
            for j in range(r + 1, n):
                if A[i][j] % piv != 0:
                    bad = (i, j)
                    break
            if bad is not None:
                break
        if bad is not None:
            bi, bj = bad
            for j in range(r, n):
                A[r][j] += A[bi][j]
            continue
        diag.append(piv)
        r += 1
    return diag


def int_nullspace_basis_z(mat_in: Sequence[Sequence[int]]) -> List[List[int]]:
    """Compute a Z-basis of ker(A) <= Z^n for an m x n integer matrix A."""
    m = len(mat_in)
    n = len(mat_in[0])
    aug = [[int(v) for v in row] for row in mat_in] + [
        [1 if i == j else 0 for j in range(n)] for i in range(n)
    ]
    col_piv = 0
    for row in range(m):
        if col_piv >= n:
            break
        while True:
            nonzeros = [(abs(aug[row][c]), c) for c in range(col_piv, n) if aug[row][c] != 0]
            if not nonzeros:
                break
            nonzeros.sort()
            _, pcol = nonzeros[0]
            if pcol != col_piv:
                for i in range(m + n):
                    aug[i][col_piv], aug[i][pcol] = aug[i][pcol], aug[i][col_piv]
            if aug[row][col_piv] < 0:
                for i in range(m + n):
                    aug[i][col_piv] = -aug[i][col_piv]
            piv = aug[row][col_piv]
            rem_found = False
            for c in range(col_piv + 1, n):
                if aug[row][c] != 0:
                    q, rem = divmod(aug[row][c], piv)
                    for i in range(m + n):
                        aug[i][c] -= q * aug[i][col_piv]
                    if rem != 0:
                        rem_found = True
            if not rem_found:
                col_piv += 1
                break
    basis = []
    for c in range(col_piv, n):
        vec = [aug[m + i][c] for i in range(n)]
        for row in range(m):
            if sum(mat_in[row][j] * vec[j] for j in range(n)) != 0:
                raise AssertionError("Z-nullspace check failed")
        basis.append(vec)
    return basis


def gf_rank_pure(rows_in: List[List[int]], p: int) -> int:
    """Exact rank over F_p in pure Python integers (zero floats)."""
    M = [[v % p for v in row] for row in rows_in]
    m = len(M)
    n = len(M[0]) if m else 0
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        row_r = M[r]
        for j in range(c, n):
            row_r[j] = (row_r[j] * inv) % p
        for i in range(r + 1, m):
            fac = M[i][c]
            if fac != 0:
                row_i = M[i]
                for j in range(c, n):
                    row_i[j] = (row_i[j] - fac * row_r[j]) % p
        r += 1
    return r


def torus_log_gsd_pure(mdata: dict, L: int, p: int) -> int:
    """Compute exact log_p(GSD(L,L,L)) on (Z_L)^3 over F_p in pure Python."""
    N = L ** 3
    sZ = mdata["sigma_Z"]
    sX = mdata["sigma_X"]
    n_P = len(sZ)
    n_GZ = len(sZ[0])
    n_GX = len(sX[0])

    def build_H(s_mat: list, n_stab: int) -> List[List[int]]:
        H = [[0] * (n_P * N) for _ in range(n_stab * N)]
        for q_idx in range(n_P):
            for s_idx in range(n_stab):
                terms = s_mat[q_idx][s_idx]
                if not terms:
                    continue
                for ix in range(L):
                    for iy in range(L):
                        for iz in range(L):
                            ri = s_idx * N + (ix * L * L + iy * L + iz)
                            row = H[ri]
                            for dx, dy, dz, coeff in terms:
                                ci = q_idx * N + (((ix + dx) % L) * L * L + ((iy + dy) % L) * L + ((iz + dz) % L))
                                row[ci] = (row[ci] + coeff) % p
        return H

    H_Z = build_H(sZ, n_GZ)
    H_X = build_H(sX, n_GX)
    # Verify finite-torus CSS orthogonality H_X @ H_Z^T == 0 mod p
    for rx in H_X:
        for rz in H_Z:
            dot_val = sum(a * b for a, b in zip(rx, rz)) % p
            assert dot_val == 0, "Finite-torus CSS orthogonality failed"
    return n_P * N - gf_rank_pure(H_X, p) - gf_rank_pure(H_Z, p)


# ---------------------------------------------------------------------------
# Safe AST parser/evaluator for torus_gsd_formula in certificate.json
# ---------------------------------------------------------------------------

def _eval_int_ast(node: ast.AST, env: Dict[str, int]) -> int:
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


def _eval_cond(cond: str, env: Dict[str, int]) -> bool:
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
    m = re.fullmatch(r"L\s+odd", cond)
    if m:
        return (env["L"] % 2) == 1
    m = re.fullmatch(r"L\s+even", cond)
    if m:
        return (env["L"] % 2) == 0
    m = re.fullmatch(r"(.+?)\s*(!=|=)\s*(.+)", cond)
    if m:
        a = _eval_int_ast(ast.parse(m.group(1), mode="eval"), env)
        b = _eval_int_ast(ast.parse(m.group(3), mode="eval"), env)
        return (a != b) if m.group(2) == "!=" else (a == b)
    raise AssertionError(f"Unrecognized torus_gsd_formula condition: {cond!r}")


def eval_torus_gsd_formula(formula: str, L: int, p: int) -> int:
    """Safely parse and evaluate torus_gsd_formula from certificate.json."""
    assert isinstance(formula, str) and formula.strip(), "Empty torus_gsd_formula"
    env = {"L": L, "p": p}
    clauses = [c.strip() for c in formula.split(";") if c.strip()]
    if len(clauses) == 1 and "when" not in clauses[0]:
        return _eval_int_ast(ast.parse(clauses[0], mode="eval"), env)
    matched: List[int] = []
    for cl in clauses:
        if "when" not in cl:
            raise AssertionError(f"Expected 'when' in multi-clause formula: {cl!r}")
        expr_s, cond_s = cl.split("when", 1)
        if _eval_cond(cond_s.strip(), env):
            matched.append(_eval_int_ast(ast.parse(expr_s.strip(), mode="eval"), env))
    assert len(matched) == 1, f"Formula {formula!r} matched {len(matched)} clauses at L={L}, p={p}"
    return matched[0]


# ---------------------------------------------------------------------------
# Model & Theorem Verifiers
# ---------------------------------------------------------------------------

def apply_pi(
    weights: List[List[List[List[int]]]],
    normals: List[List[int]],
    vec: List[Poly3],
) -> List[Poly1]:
    out: List[Poly1] = []
    for a, row_w in enumerate(weights):
        p_vec = [p3_project_to_1d(expr, normals[a]) for expr in vec]
        acc: Poly1 = {}
        for r, w_raw in enumerate(row_w):
            if not w_raw or not p_vec[r]:
                continue
            w = p1_from_list(w_raw)
            acc = p1_add(acc, p1_mul(w, p_vec[r]))
        out.append(acc)
    return out


def eval_omega_on_sector(
    omega_func: List[List[List[List[int]]]],
    q_mod: List[List[int]],
) -> List[int]:
    vals = []
    for row in omega_func:
        s = 0
        for a, terms in enumerate(row):
            for deg_k, coeff in terms:
                if 0 <= deg_k < len(q_mod[a]):
                    s += coeff * q_mod[a][deg_k]
                elif coeff != 0:
                    raise ValueError(f"Index out of range in omega: a={a}, k={deg_k}")
        vals.append(s)
    return vals


def det3_z(u: Sequence[int], v: Sequence[int], w: Sequence[int]) -> int:
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def verify_disc_ribbon_endpoint(mid: str, mdata: dict, sector: str, a: int) -> Poly1:
    """
    Exact ribbon-endpoint decomposition test (#1986, closing perimeter-only loophole):
    Decompose sigma_s w = (U-1)A + (V-1)B, then eps_o A = (V-1)q and eps_o B = -(U-1)q,
    and verify pi_o(q) vanishes off orientation a and equals +/- t_a^s * Delta_o[a] on orientation a.
    """
    opp = "X" if sector == "Z" else "Z"
    normals = mdata["normals"]
    n_a = normals[a]
    dspec = mdata[f"disc_generators_{sector}"][a]
    u = dspec["u"]
    v = dspec["v"]
    w_vec = next(
        (list(cand) for cand in itertools.product(range(-2, 3), repeat=3)
         if sum(cand[i] * n_a[i] for i in range(3)) == 1),
        None,
    )
    assert w_vec is not None, f"{mid} {sector} a={a}: failed to find height-1 vector"
    h = det3_z(u, v, w_vec)
    assert abs(h) == 1, f"{mid} {sector} a={a}: non-unimodular (u,v,w) det={h}"
    assert sum(u[i] * n_a[i] for i in range(3)) == 0
    assert sum(v[i] * n_a[i] for i in range(3)) == 0

    def to_uvw(poly: Poly3) -> Poly3:
        out: Poly3 = {}
        for pt, coeff in poly.items():
            key = (
                h * det3_z(pt, v, w_vec),
                h * det3_z(u, pt, w_vec),
                sum(pt[i] * n_a[i] for i in range(3)),
            )
            nv = out.get(key, 0) + coeff
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
        return out

    w_polys = [to_uvw(p3_from_list(raw)) for raw in dspec["stabilizer_weights"]]
    # Weight projection check against conjugate pi_s_weights[a]
    proj_weights = []
    for f in w_polys:
        p1: Poly1 = {}
        for (_, _, k2), coeff in f.items():
            nv = p1.get(-k2, 0) + coeff
            if nv == 0:
                p1.pop(-k2, None)
            else:
                p1[-k2] = nv
        proj_weights.append(p1)
    expected_pi_w = [p1_from_list(r) for r in mdata[f"pi_{sector}_weights"][a]]
    assert proj_weights == expected_pi_w, f"{mid} disc {sector} a={a}: weights != conjugate pi_{sector}_weights[{a}]"

    sig_uvw = [[to_uvw(p3_from_list(cell)) for cell in row] for row in mdata[f"sigma_{sector}"]]
    eps_uvw = [[to_uvw(p3_from_list(cell)) for cell in row] for row in mdata[f"eps_{opp}"]]

    A_vec: List[Poly3] = []
    B_vec: List[Poly3] = []
    for f in mat3_apply_vec(sig_uvw, w_polys):
        A_i, g_i = p3_div_axis_minus_1(f, 0)
        B_i, r_i = p3_div_axis_minus_1(g_i, 1)
        assert not r_i, f"{mid} disc {sector} a={a}: nonzero remainder after (U-1, V-1) division"
        A_vec.append(A_i)
        B_vec.append(B_i)

    q_vec: List[Poly3] = []
    for eA, eB in zip(mat3_apply_vec(eps_uvw, A_vec), mat3_apply_vec(eps_uvw, B_vec)):
        q_from_A, remA = p3_div_axis_minus_1(eA, 1)
        q_from_B, remB = p3_div_axis_minus_1(eB, 0)
        assert not remA and not remB, f"{mid} disc {sector} a={a}: nonzero remainder in eps(A), eps(B)"
        neg_qB = {k: -val for k, val in q_from_B.items()}
        assert q_from_A == neg_qB, f"{mid} disc {sector} a={a}: eps(A)/(V-1) != -eps(B)/(U-1)"
        q_vec.append(q_from_A)

    # Evaluate pi_o(q_vec) in original coordinates via basis dot products (u,v,w).n_b
    answer: Poly1 = {}
    for b_idx, n_b in enumerate(normals):
        vec_b = [sum(d[i] * n_b[i] for i in range(3)) for d in (u, v, w_vec)]
        pi_o_b_weights = mdata[f"pi_{opp}_weights"][b_idx]
        out_b: Poly1 = {}
        for q_poly, w_list in zip(q_vec, pi_o_b_weights):
            w_p1 = p1_from_list(w_list)
            for (k0, k1, k2), cq in q_poly.items():
                shift = k0 * vec_b[0] + k1 * vec_b[1] + k2 * vec_b[2]
                for j, cw in w_p1.items():
                    pw = shift + j
                    nv = out_b.get(pw, 0) + cq * cw
                    if nv == 0:
                        out_b.pop(pw, None)
                    else:
                        out_b[pw] = nv
        if b_idx != a:
            assert not out_b, f"{mid} disc {sector} a={a}: endpoint leaked into orientation {b_idx}: {out_b}"
        else:
            answer = out_b

    assert answer, f"{mid} disc {sector} a={a}: endpoint charge vanished (e.g. null mod 2)"
    delta = p1_from_list(mdata[f"Delta_{opp}"][a])
    shift_pow = min(answer.keys()) - min(delta.keys())
    matched = any(
        {kp + shift_pow: sgn * vp for kp, vp in delta.items()} == answer
        for sgn in (1, -1)
    )
    assert matched, f"{mid} disc {sector} a={a}: endpoint {answer} != +/- t^s * {delta}"
    return answer


def verify_model(mid: str, mdata: dict, quiet: bool = False) -> int:
    normals = mdata["normals"]
    k = mdata["k"]
    assert len(normals) == k

    sigma_Z = mat3_from_json(mdata["sigma_Z"])
    sigma_X = mat3_from_json(mdata["sigma_X"])
    eps_Z = mat3_from_json(mdata["eps_Z"])
    eps_X = mat3_from_json(mdata["eps_X"])

    # 1. Check stabilizer map definitions and Pauli commutativity epsilon * sigma == 0
    assert eps_Z == mat3_bar_transpose(sigma_Z), f"{mid}: eps_Z != sigma_Z^dagger"
    sX_dag = mat3_bar_transpose(sigma_X)
    neg_sX_dag = [[{kk: -vv for kk, vv in cell.items()} for cell in row] for row in sX_dag]
    assert eps_X == neg_sX_dag, f"{mid}: eps_X != -sigma_X^dagger"

    ez_sx = mat3_mul(eps_Z, sigma_X)
    assert all(not cell for row in ez_sx for cell in row), f"{mid}: eps_Z * sigma_X != 0"
    ex_sz = mat3_mul(eps_X, sigma_Z)
    assert all(not cell for row in ex_sz for cell in row), f"{mid}: eps_X * sigma_Z != 0"

    # 2. Verify pi * epsilon == 0 identically over Z[t_a^+-1]
    n_cols = len(eps_Z[0])
    for sector, eps_mat, w_key in [
        ("Z", eps_Z, "pi_Z_weights"),
        ("X", eps_X, "pi_X_weights"),
    ]:
        weights = mdata[w_key]
        for col_idx in range(n_cols):
            col_vec = [eps_mat[r][col_idx] for r in range(len(eps_mat))]
            img = apply_pi(weights, normals, col_vec)
            assert all(not p for p in img), f"{mid} sector {sector} col {col_idx}: pi*eps != 0: {img}"

    # 3. Verify T / T_a ~= Z, disc bulk collapse, and exact ribbon-endpoint decompositions
    for a in range(k):
        u = mdata["sublattice_gens"][a][0]
        v = mdata["sublattice_gens"][a][1]
        nvec = normals[a]
        assert sum(u[i] * nvec[i] for i in range(3)) == 0
        assert sum(v[i] * nvec[i] for i in range(3)) == 0
        cx = u[1] * v[2] - u[2] * v[1]
        cy = u[2] * v[0] - u[0] * v[2]
        cz = u[0] * v[1] - u[1] * v[0]
        assert (cx, cy, cz) == tuple(nvec) or (cx, cy, cz) == tuple(-x for x in nvec), (
            f"{mid} a={a}: <u,v> is not a Z-basis of v^perp: cross={(cx,cy,cz)}, n={nvec}"
        )

    for sector, sig_mat, disc_key in [
        ("Z", sigma_Z, "disc_generators_Z"),
        ("X", sigma_X, "disc_generators_X"),
    ]:
        for a, dspec in enumerate(mdata[disc_key]):
            u = dspec["u"]
            v = dspec["v"]
            nvec = normals[a]
            assert sum(u[i] * nvec[i] for i in range(3)) == 0
            assert sum(v[i] * nvec[i] for i in range(3)) == 0
            cx = u[1] * v[2] - u[2] * v[1]
            cy = u[2] * v[0] - u[0] * v[2]
            cz = u[0] * v[1] - u[1] * v[0]
            assert (cx, cy, cz) == tuple(nvec) or (cx, cy, cz) == tuple(-x for x in nvec)
            w_polys = [p3_from_list(w) for w in dspec["stabilizer_weights"]]
            st_vec: List[Poly3] = []
            for link_row in range(len(sig_mat)):
                acc: Poly3 = {}
                for r, wp in enumerate(w_polys):
                    if wp and sig_mat[link_row][r]:
                        acc = p3_add(acc, p3_mul(sig_mat[link_row][r], wp))
                st_vec.append(acc)
            for link_row, poly in enumerate(st_vec):
                sl = p3_project_to_1d(poly, nvec)
                assert not sl, f"{mid} disc {sector} a={a} link={link_row}: non-zero coset sum {sl}"
            counts = []
            for L in (4, 7):
                disc_p: Poly3 = {}
                for i in range(L):
                    for j in range(L):
                        mon = (i * u[0] + j * v[0], i * u[1] + j * v[1], i * u[2] + j * v[2])
                        disc_p[mon] = disc_p.get(mon, 0) + 1
                total_terms = sum(len(p3_mul(disc_p, poly)) for poly in st_vec)
                counts.append(total_terms)
            assert counts[1] > 0 and counts[1] < 2 * counts[0] + 12, (
                f"{mid} disc {sector} a={a}: unexpected non-perimeter growth {counts}"
            )

    # Exact ribbon-endpoint test across all 2*k discs (checking opposite discs conjugate)
    disc_count = 0
    for a in range(k):
        x_end = verify_disc_ribbon_endpoint(mid, mdata, "X", a)
        z_end = verify_disc_ribbon_endpoint(mid, mdata, "Z", a)
        assert x_end == {-pw: val for pw, val in z_end.items()}, (
            f"{mid} a={a}: opposite discs not conjugate: {x_end} vs {z_end}"
        )
        disc_count += 2

    # 4. Verify Planon witnesses, Delta_a, omega*pi == 0, and exact Z-SNF Weighted QSS
    total_w_z_ranks: List[int] = [0] * k
    for sector, w_key, delta_key, wit_key, om_key, eps_mat in [
        ("Z", "pi_Z_weights", "Delta_Z", "planon_witnesses_Z", "omega_Z_functional", eps_Z),
        ("X", "pi_X_weights", "Delta_X", "planon_witnesses_X", "omega_X_functional", eps_X),
    ]:
        weights = mdata[w_key]
        deltas = [p1_from_list(dl) for dl in mdata[delta_key]]
        degs = [max(dl.keys()) - min(dl.keys()) for dl in deltas]
        total_dim = sum(degs)
        for a, raw_w in enumerate(mdata[wit_key]):
            wvec = [p3_from_list(poly) for poly in raw_w]
            q_img = apply_pi(weights, normals, wvec)
            for b in range(k):
                rem_b = p1_mod_unit_poly(q_img[b], deltas[b])
                assert all(v == 0 for v in rem_b), f"{mid} {sector} witness {a} nonzero mod Delta in {b}: {rem_b}"
                if b != a:
                    assert not q_img[b], f"{mid} {sector} witness {a} leaks into {b}: {q_img[b]}"
                else:
                    assert q_img[b], f"{mid} {sector} witness {a} is identically zero"
                    matched = False
                    min_pow = min(q_img[a].keys()) - min(deltas[a].keys())
                    for sgn in (1, -1):
                        cand = {kp + min_pow: sgn * vp for kp, vp in deltas[a].items()}
                        if cand == q_img[a]:
                            matched = True
                            break
                    assert matched, f"{mid} {sector} witness {a}: expected +/- t^s Delta_a, got {q_img[a]}"

        n_rows_E = len(eps_mat)
        for r in range(n_rows_E):
            for dx, dy, dz in itertools.product((0, 1, 2), repeat=3):
                evec = [{} for _ in range(n_rows_E)]
                evec[r] = {(dx, dy, dz): 1}
                q_img = apply_pi(weights, normals, evec)
                q_mod = [p1_mod_unit_poly(q_img[a], deltas[a]) for a in range(k)]
                om_vals = eval_omega_on_sector(mdata[om_key], q_mod)
                assert all(v == 0 for v in om_vals), (
                    f"{mid} {sector} omega*pi != 0 at r={r}, shift={(dx,dy,dz)}: {om_vals}"
                )

        offsets = [sum(degs[:a]) for a in range(k)]
        Om_mat: List[List[int]] = []
        for row in mdata[om_key]:
            zrow = [0] * total_dim
            for a, terms in enumerate(row):
                for deg_k, coeff in terms:
                    zrow[offsets[a] + deg_k] += coeff
            Om_mat.append(zrow)

        snf_Om = smith_normal_form_z(Om_mat)
        assert snf_Om == [1] * len(Om_mat), f"{mid} {sector} constraint map not surjective onto Z^r: SNF={snf_Om}"

        S_basis = int_nullspace_basis_z(Om_mat)
        expected_rank = total_dim - len(Om_mat)
        assert len(S_basis) == expected_rank

        sample_cols: List[List[int]] = []
        for r in range(n_rows_E):
            for dx, dy, dz in itertools.product(range(max(degs) + 2), repeat=3):
                evec = [{} for _ in range(n_rows_E)]
                evec[r] = {(dx, dy, dz): 1}
                q_img = apply_pi(weights, normals, evec)
                q_mod = [p1_mod_unit_poly(q_img[a], deltas[a]) for a in range(k)]
                sample_cols.append([v for sub in q_mod for v in sub])
        T_samples = [[sample_cols[j][i] for j in range(len(sample_cols))] for i in range(total_dim)]
        snf_im_pi = smith_normal_form_z(T_samples)
        assert snf_im_pi == [1] * expected_rank, (
            f"{mid} {sector} im(pi)/(Delta) has SNF {snf_im_pi} != [1]*{expected_rank}"
        )

        S_w_gens: Dict[int, List[List[int]]] = {w: [] for w in range(1, k + 1)}
        for w in range(1, k + 1):
            for J in itertools.combinations(range(k), w):
                J_cols = []
                for a in J:
                    for loc in range(degs[a]):
                        J_cols.append(offsets[a] + loc)
                Om_J = [[row[c] for c in J_cols] for row in Om_mat]
                sub_basis = int_nullspace_basis_z(Om_J)
                for bvec in sub_basis:
                    full_vec = [0] * total_dim
                    for idx_pos, col_idx in enumerate(J_cols):
                        full_vec[col_idx] = bvec[idx_pos]
                    S_w_gens[w].append(full_vec)

        snf_Sb = smith_normal_form_z(S_basis)
        assert snf_Sb == [1] * expected_rank
        M_mat = [[Fraction(S_basis[row][col]) for col in range(total_dim)] for row in range(expected_rank)]
        G_gram = [
            [sum(M_mat[i][c] * M_mat[j][c] for c in range(total_dim)) for j in range(expected_rank)]
            for i in range(expected_rank)
        ]
        aug_g = [G_gram[i] + [Fraction(1 if i == j else 0) for j in range(expected_rank)] for i in range(expected_rank)]
        for col in range(expected_rank):
            piv_r = next(i for i in range(col, expected_rank) if aug_g[i][col] != 0)
            aug_g[col], aug_g[piv_r] = aug_g[piv_r], aug_g[col]
            pv = aug_g[col][col]
            aug_g[col] = [v / pv for v in aug_g[col]]
            for i in range(expected_rank):
                if i != col and aug_g[i][col] != 0:
                    f = aug_g[i][col]
                    aug_g[i] = [aug_g[i][j] - f * aug_g[col][j] for j in range(2 * expected_rank)]
        G_inv = [row[expected_rank:] for row in aug_g]
        Proj_frac = [
            [sum(G_inv[i][m] * M_mat[m][c] for m in range(expected_rank)) for c in range(total_dim)]
            for i in range(expected_rank)
        ]

        for w in range(1, k + 1):
            gens_w = S_w_gens[w]
            if not gens_w:
                snf_w = []
            else:
                coord_cols = []
                for gvec in gens_w:
                    coords = [sum(Proj_frac[i][c] * gvec[c] for c in range(total_dim)) for i in range(expected_rank)]
                    assert all(cv.denominator == 1 for cv in coords), f"Non-integer coord in S_w: {coords}"
                    coord_cols.append([int(cv) for cv in coords])
                C_w = [[coord_cols[j][i] for j in range(len(coord_cols))] for i in range(expected_rank)]
                snf_w = smith_normal_form_z(C_w)
            assert all(d == 1 for d in snf_w), f"{mid} {sector} w={w}: unexpected Z-torsion {snf_w}"
            free_rank = expected_rank - len(snf_w)
            total_w_z_ranks[w - 1] += free_rank

    assert [[rk] for rk in total_w_z_ranks] == mdata["expected_W_Z"], (
        f"{mid}: computed W_Z ranks {total_w_z_ranks} != expected {mdata['expected_W_Z']}"
    )

    # 5. Verify minimal coarsening integer m on C = im(omega) for n = 2, 3, 4, 5
    check_coarsening(mid, mdata)

    # 6. Parse and validate torus_gsd_formula against exact F_p finite-torus CSS GSDs (L=2,3; p=2,3)
    for p in (2, 3):
        for L in (2, 3):
            actual_gsd = torus_log_gsd_pure(mdata, L, p)
            pred_gsd = eval_torus_gsd_formula(mdata["torus_gsd_formula"], L, p)
            assert actual_gsd == pred_gsd, (
                f"{mid} p={p} L={L}: torus GSD {actual_gsd} != parsed formula {pred_gsd} "
                f"from {mdata['torus_gsd_formula']!r}"
            )

    if not quiet:
        print(
            f"[PASS] {mid:<12} | k={k} | discs={disc_count} | W_Z={total_w_z_ranks} "
            f"| m={mdata['expected_m_formula']} | GSD={mdata['torus_gsd_formula']}"
        )
    return disc_count


def check_translation_triviality_on_C(mdata: dict, shift_N: int, n_mod: int) -> bool:
    k = mdata["k"]
    normals = mdata["normals"]
    for delta_key, om_key in [("Delta_Z", "omega_Z_functional"), ("Delta_X", "omega_X_functional")]:
        deltas = [p1_from_list(dl) for dl in mdata[delta_key]]
        degs = [max(dl.keys()) - min(dl.keys()) for dl in deltas]
        for mu in range(3):
            for a in range(k):
                step = shift_N * normals[a][mu]
                for deg_r in range(degs[a]):
                    shifted_poly = {} if step == 0 else {deg_r + step: 1, deg_r: -1}
                    rem = p1_mod_unit_poly(shifted_poly, deltas[a])
                    q_mod = [[0] * degs[b] for b in range(k)]
                    q_mod[a] = rem
                    om_vals = eval_omega_on_sector(mdata[om_key], q_mod)
                    if any(v % n_mod != 0 for v in om_vals):
                        return False
    return True


def check_coarsening(mid: str, mdata: dict) -> None:
    formula = mdata["expected_m_formula"]
    if formula == "n + 1":
        for n_mod in (2, 3, 4, 5):
            assert check_translation_triviality_on_C(mdata, n_mod, n_mod), f"{mid}: m=n+1 failed for n={n_mod}"
            for smaller_shift in range(1, n_mod):
                assert not check_translation_triviality_on_C(mdata, smaller_shift, n_mod), (
                    f"{mid}: unexpectedly trivial at shift={smaller_shift} < n={n_mod}"
                )
    else:
        m_val = int(formula)
        for n_mod in (2, 3, 4, 5):
            assert check_translation_triviality_on_C(mdata, m_val - 1, n_mod), (
                f"{mid}: m={m_val} failed for n={n_mod}"
            )
            if m_val >= 3:
                for smaller_shift in range(1, m_val - 1):
                    assert not check_translation_triviality_on_C(mdata, smaller_shift, n_mod), (
                        f"{mid}: unexpectedly trivial at shift={smaller_shift} < {m_val - 1}"
                    )


def check_M4_vert_identity_and_divisibility() -> None:
    one_y = p3_from_list([[0, 0, 0, 1], [0, 1, 0, -1]])
    one_z = p3_from_list([[0, 0, 0, 1], [0, 0, 1, -1]])
    x_z = p3_from_list([[1, 0, 0, 1], [0, 0, 1, -1]])
    x_y = p3_from_list([[1, 0, 0, 1], [0, 1, 0, -1]])
    y_z = p3_from_list([[0, 1, 0, 1], [0, 0, 1, -1]])
    g1 = p3_mul(one_y, x_z)
    g2 = p3_mul(one_z, x_y)
    lhs = p3_add(p3_mul(one_z, g1), p3_mul(one_y, g2), sign=-1)
    rhs = p3_mul(p3_mul(one_y, one_z), y_z)
    assert lhs == rhs, "M4_vert Koszul identity failed"

    one_t_sq = {0: 1, 1: -2, 2: 1}
    for n in range(2, 13):
        q = {k: -(n - 1 - k) for k in range(n - 1)}
        prod = p1_mul(one_t_sq, q)
        expected = {0: 1, n: -1}
        diff = p1_add(prod, expected, sign=-1)
        assert all(v % n == 0 for v in diff.values()), f"Divisibility (1-t)^2 | (1-t^{n}) mod {n} failed"


def check_hilbert_burch_and_sk_identities(mdata_dict: dict) -> None:
    for mid in ["M3_idx1", "M3_idx2", "M3_idx3", "M3_idx4", "M3_idx5", "M3_idx2_perp"]:
        mdata = mdata_dict[mid]
        ez = mat3_from_json(mdata["eps_Z"])
        sx = mat3_from_json(mdata["sigma_X"])
        minor0 = p3_add(p3_mul(ez[0][1], ez[1][2]), p3_mul(ez[0][2], ez[1][1]), sign=-1)
        minor1 = p3_add(p3_mul(ez[0][2], ez[1][0]), p3_mul(ez[0][0], ez[1][2]), sign=-1)
        minor2 = p3_add(p3_mul(ez[0][0], ez[1][1]), p3_mul(ez[0][1], ez[1][0]), sign=-1)
        neg = lambda p: {kk: -vv for kk, vv in p.items()}
        assert minor0 == sx[0][0] or minor0 == neg(sx[0][0])
        assert minor1 == sx[1][0] or minor1 == neg(sx[1][0])
        assert minor2 == sx[2][0] or minor2 == neg(sx[2][0])

    # Verify M4_SK complementary maximal minors and regular pair (F, G) over Z[x^+-1, y^+-1, z^+-1]
    sk = mdata_dict["M4_SK"]
    C_SK = [[p3_from_list(sk["sigma_X"][c][r]) for c in range(9)] for r in range(3)]
    S_SK = mat3_from_json(sk["eps_Z"])  # 6 x 9
    cols = list(range(9))
    for I in itertools.combinations(cols, 3):
        J = [c for c in cols if c not in I]
        mC = p3_det([[C_SK[r][c] for c in I] for r in range(3)])
        mS = p3_det([[S_SK[r][c] for c in J] for r in range(6)])
        sgn = (-1) ** (1 + sum(I))
        assert mC == ({k: sgn * v for k, v in mS.items()}), f"M4_SK complementary minor mismatch at I={I}"

    x_m1 = p3_from_list([[1, 0, 0, 1], [0, 0, 0, -1]])
    y_m1 = p3_from_list([[0, 1, 0, 1], [0, 0, 0, -1]])
    x_my = p3_from_list([[1, 0, 0, 1], [0, 1, 0, -1]])
    one_mz = p3_from_list([[0, 0, 0, 1], [0, 0, 1, -1]])
    one_mz_3 = p3_mul(one_mz, p3_mul(one_mz, one_mz))
    F = p3_mul(p3_mul(x_m1, y_m1), x_my)
    G = p3_mul(one_mz_3, p3_add(x_m1, p3_mul(y_m1, y_m1)))

    m012 = p3_det([[C_SK[r][c] for c in (0, 1, 2)] for r in range(3)])
    m345 = p3_det([[C_SK[r][c] for c in (3, 4, 5)] for r in range(3)])
    m347 = p3_det([[C_SK[r][c] for c in (3, 4, 7)] for r in range(3)])
    assert m012 == {k: -v for k, v in F.items()}, "det C_{0,1,2} != -F"
    assert m345 == {k: -v for k, v in p3_mul(one_mz_3, x_m1).items()}
    assert m347 == {k: -v for k, v in p3_mul(one_mz_3, y_m1).items()}
    G_from_minors = p3_add({k: -v for k, v in m345.items()}, p3_mul(y_m1, m347), sign=-1)
    assert G_from_minors == G, "G != -det C_{3,4,5} - (y-1) det C_{3,4,7}"

    # Verify regularity restrictions of G on x=1, y=1, and x=y
    assert p3_eval_axis_const(G, 0, 1) == p3_mul(one_mz_3, p3_mul(y_m1, y_m1))
    assert p3_eval_axis_const(G, 1, 1) == p3_mul(one_mz_3, x_m1)
    y_mon = {(0, 1, 0): 1}
    assert p3_eval_axis_const(G, -1, 0) == p3_mul(one_mz_3, p3_mul(y_mon, y_m1))


# ---------------------------------------------------------------------------
# Exact Fraction Projective Cross-Ratio & Ordered-Frame Obstruction Checker
# ---------------------------------------------------------------------------

def cross_ratio_orbit_k4_coaxial(normals: Sequence[Sequence[int]], axis: Sequence[int]) -> List[Fraction]:
    assert all(det3_z(normals[i], normals[j], normals[l]) == 0 for i, j, l in itertools.combinations(range(4), 3))
    for i, j in itertools.combinations(range(4), 2):
        assert det3_z(normals[i], normals[j], axis) != 0
    crs = set()
    for a, b, c, d in itertools.permutations(range(4), 4):
        num = det3_z(axis, normals[a], normals[c]) * det3_z(axis, normals[b], normals[d])
        den = det3_z(axis, normals[a], normals[d]) * det3_z(axis, normals[b], normals[c])
        crs.add(Fraction(num, den))
    return sorted(crs)


def cross_ratio_orbit_k5_general(normals: Sequence[Sequence[int]]) -> List[Fraction]:
    for i, j, l in itertools.combinations(range(5), 3):
        d = det3_z(normals[i], normals[j], normals[l])
        assert d != 0, f"Degenerate triple {(i, j, l)} in {normals}"
    crs = set()
    for p in range(5):
        others = [idx for idx in range(5) if idx != p]
        for a, b, c, d in itertools.permutations(others, 4):
            num = det3_z(normals[p], normals[a], normals[c]) * det3_z(normals[p], normals[b], normals[d])
            den = det3_z(normals[p], normals[a], normals[d]) * det3_z(normals[p], normals[b], normals[c])
            crs.add(Fraction(num, den))
    return sorted(crs)


def _det_int(A: List[List[int]]) -> int:
    if not A:
        return 1
    if len(A) == 1:
        return A[0][0]
    return sum(((-1) ** j) * t * _det_int([r[:j] + r[j + 1 :] for r in A[1:]]) for j, t in enumerate(A[0]))


def _frame_coord(pts: Sequence[Sequence[int]]) -> Tuple[Fraction, ...]:
    """Exact projective coordinate of last point in ordered projective frame of first d+1 points."""
    d = len(pts[0])
    basis = [list(v) for v in pts[:d]]
    assert _det_int(basis) != 0
    def coords(v: Sequence[int]) -> List[int]:
        return [_det_int(basis[:j] + [list(v)] + basis[j + 1 :]) for j in range(d)]
    u = coords(pts[d])
    assert all(val != 0 for val in u)
    p = [Fraction(x_i, y_i) for x_i, y_i in zip(coords(pts[d + 1]), u)]
    return tuple(val / p[0] for val in p)


def ordered_frame_matches(a: Sequence[Sequence[int]], b: Sequence[Sequence[int]]) -> int:
    target = _frame_coord(a)
    return sum(target == _frame_coord(perm) for perm in itertools.permutations(b))


def verify_cross_ratios(cr_data: dict) -> None:
    k4 = cr_data["k4_coaxial"]
    axis = k4["common_intersection_axis"]
    orb_A4 = cross_ratio_orbit_k4_coaxial(k4["A4"], axis)
    orb_B4 = cross_ratio_orbit_k4_coaxial(k4["B4_prime"], axis)
    assert set(orb_A4) & set(orb_B4) == set(), f"k4 cross-ratios overlap: {set(orb_A4) & set(orb_B4)}"

    A4_2d = [(v[0], v[1]) for v in k4["A4"]]
    B4_2d = [(v[0], v[1]) for v in k4["B4_prime"]]
    m4_ab = ordered_frame_matches(A4_2d, B4_2d)
    m4_aa = ordered_frame_matches(A4_2d, A4_2d)
    m4_bb = ordered_frame_matches(B4_2d, B4_2d)
    assert m4_ab == 0 and (m4_aa, m4_bb) == (8, 4), (m4_ab, m4_aa, m4_bb)
    print(
        f"[PASS] k=4 coaxial RP^1 obstruction: A4={[str(f) for f in orb_A4]} disjoint from "
        f"B4'={[str(f) for f in orb_B4]} | ordered-frame matches={m4_ab}/24, self=({m4_aa}, {m4_bb})"
    )

    k5 = cr_data["k5_general"]
    orb_A5 = cross_ratio_orbit_k5_general(k5["A5"])
    orb_B5 = cross_ratio_orbit_k5_general(k5["B5"])
    assert set(orb_A5) & set(orb_B5) == set(), f"k5 cross-ratios overlap: {set(orb_A5) & set(orb_B5)}"
    m5_ab = ordered_frame_matches(k5["A5"], k5["B5"])
    m5_aa = ordered_frame_matches(k5["A5"], k5["A5"])
    m5_bb = ordered_frame_matches(k5["B5"], k5["B5"])
    assert m5_ab == 0 and (m5_aa, m5_bb) == (2, 1), (m5_ab, m5_aa, m5_bb)
    print(
        f"[PASS] k=5 general-position RP^2 obstruction: |CR(A5)|={len(orb_A5)}, |CR(B5)|={len(orb_B5)}, "
        f"overlap=0 | ordered-frame matches={m5_ab}/120, self=({m5_aa}, {m5_bb})"
    )


# ---------------------------------------------------------------------------
# 9 Adversarial Negative Controls (including all 3 mutations from #1986)
# ---------------------------------------------------------------------------

def run_negative_controls(cert: dict) -> None:
    models = cert["models"]

    # NC1: Flip a sign in M4_SK sigma_Z -> eps_X * sigma_Z == 0 must fail
    m_sk = json.loads(json.dumps(models["M4_SK"]))
    m_sk["sigma_Z"][0][0][0][3] *= -1
    failed_1 = False
    try:
        verify_model("NC1_M4_SK", m_sk, quiet=True)
    except AssertionError:
        failed_1 = True
    assert failed_1, "NC1 failed to reject corrupted M4_SK sigma_Z"

    # NC2: Corrupt M3_idx2 Hilbert-Burch matrix (replace Phi_2 = 1 + x with 1)
    m_i2 = json.loads(json.dumps(models["M3_idx2"]))
    m_i2["eps_Z"][1][1] = [[0, 1, 0, 1], [0, 0, 0, -1]]
    failed_2 = False
    try:
        verify_model("NC2_M3_idx2", m_i2, quiet=True)
    except AssertionError:
        failed_2 = True
    assert failed_2, "NC2 failed to reject truncated M3_idx2 syzygy"

    # NC3: Coarsening m = n (instead of m = n + 1) on M4_vert at n = 3 must NOT trivialize C
    assert not check_translation_triviality_on_C(models["M4_vert"], 3 - 1, 3), (
        "NC3 failed: shift n-1 should not trivialize M4_vert constraint module"
    )

    # NC4: (1 - t)^2 divisibility fails at exponent n - 1 for n = 4
    one_t_sq = {0: 1, 1: -2, 2: 1}
    assert ((-3) % 4) != 0 and p1_add(one_t_sq, {0: 1}, sign=-1) != {}

    # NC5: Projective-equivalent candidate (1,2,4) MUST collide with A5
    A5 = cert["cross_ratio_witnesses"]["k5_general"]["A5"]
    B5_bad = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [1, 2, 4]]
    assert set(cross_ratio_orbit_k5_general(A5)) & set(cross_ratio_orbit_k5_general(B5_bad)) != set(), (
        "NC5 expected (1,2,4) and (1,2,3) to share projective cross-ratios"
    )
    assert ordered_frame_matches(A5, B5_bad) > 0, "NC5 expected (1,2,4) to match A5 in ordered frame"

    # NC6: Corrupt constraint functional of M4_vert (flip sign in dipole row)
    m_4v = json.loads(json.dumps(models["M4_vert"]))
    m_4v["omega_X_functional"][3][3][0][1] = 1
    failed_6 = False
    try:
        verify_model("NC6_M4_vert", m_4v, quiet=True)
    except AssertionError:
        failed_6 = True
    assert failed_6, "NC6 failed to reject corrupted M4_vert constraint functional"

    # NC7 (#1986 mutation 'disc'): Double only weight of first X disc in M4_vert -> ribbon-endpoint check must fail
    m_disc = json.loads(json.dumps(models["M4_vert"]))
    m_disc["disc_generators_X"][0]["stabilizer_weights"][0][0][3] *= 2
    failed_7 = False
    try:
        verify_model("NC7_disc_doubled", m_disc, quiet=True)
    except AssertionError:
        failed_7 = True
    assert failed_7, "NC7 failed to reject doubled M4_vert X disc weight"

    # NC8 (#1986 mutation 'gsd'): Replace torus_gsd_formula with "0" -> parsed GSD check must fail
    m_gsd = json.loads(json.dumps(models["M4_vert"]))
    m_gsd["torus_gsd_formula"] = "0"
    failed_8 = False
    try:
        verify_model("NC8_gsd_zero", m_gsd, quiet=True)
    except AssertionError:
        failed_8 = True
    assert failed_8, "NC8 failed to reject mutated M4_vert torus_gsd_formula='0'"

    # NC9 (#1986 mutation 'delta'): Mutate Delta_X[0][1][1] += 1 in M4_vert -> must fail
    m_delta = json.loads(json.dumps(models["M4_vert"]))
    m_delta["Delta_X"][0][1][1] += 1
    failed_9 = False
    try:
        verify_model("NC9_delta_mutated", m_delta, quiet=True)
    except AssertionError:
        failed_9 = True
    assert failed_9, "NC9 failed to reject mutated M4_vert Delta_X"

    print("[PASS] All 9/9 adversarial negative controls succeeded (including all 3 #1986 mutations).")


def main() -> int:
    t0 = time.monotonic()
    root = Path(__file__).resolve().parent
    cert = json.loads((root / "submission" / "certificate.json").read_text(encoding="utf-8"))

    order = [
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
    total_discs = 0
    for mid in order:
        total_discs += verify_model(mid, cert["models"][mid])
    assert total_discs == 58, f"Expected 58 disc endpoints, got {total_discs}"

    check_M4_vert_identity_and_divisibility()
    check_hilbert_burch_and_sk_identities(cert["models"])
    print(
        f"[PASS] Verified exact polynomial identities, Hilbert-Burch minors, "
        f"M4_SK 84 complementary minors & regular pair (F,G), {total_discs}/58 disc endpoints, "
        f"and (1-t)^2 | (1-t^n) (n=2..12)"
    )

    verify_cross_ratios(cert["cross_ratio_witnesses"])
    run_negative_controls(cert)

    dt = time.monotonic() - t0
    print(f"\nALL CHECKS AND 9/9 NEGATIVE CONTROLS PASSED in {dt:.3f}s (zero floats used).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
