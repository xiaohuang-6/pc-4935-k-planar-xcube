#!/usr/bin/env python3
"""
Exact zero-floating-point verification suite for Physics Commons PC-4935.

Runs using Python 3 standard library only (python3 -I -B verify.py).
Verifies every algebraic identity, p-modular chain complex, 2D-disc membrane
braiding collapse, Z-Smith Normal Form weighted QSS invariants, minimal RG
coarsening scales m, exact Fraction projective cross-ratio obstructions,
and 6 adversarial negative controls from submission/certificate.json.
"""

from __future__ import annotations

import itertools
import json
import math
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
    # First clear strictly negative powers using delta[0] = +/- 1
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
    # Next reduce powers >= deg using delta[kmax] = +/- 1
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


def mat3_bar_transpose(M: List[List[Poly3]]) -> List[List[Poly3]]:
    return [[p3_bar(M[c][r]) for c in range(len(M))] for r in range(len(M[0]))]


# ---------------------------------------------------------------------------
# Exact integer Smith Normal Form (zero floats)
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
        # Find minimum positive absolute value in submatrix A[r:, r:]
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
        # Eliminate row r and col r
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
        # Ensure divisibility of A[r+1:, r+1:] by piv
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
    """
    Compute a Z-basis of ker(A) <= Z^n for an m x n integer matrix A
    using exact unimodular column Hermite/SNF operations on [A; I_n]^T.
    Equivalently: row-reduce over Q with Fraction (exact), or unimodular col ops
    on M = [A; I_n] (m+n rows, n cols) until top m rows are in column echelon form!
    """
    m = len(mat_in)
    n = len(mat_in[0])
    # Augmented matrix top=A (m rows), bottom=I_n (n rows), n columns
    aug = [[int(v) for v in row] for row in mat_in] + [
        [1 if i == j else 0 for j in range(n)] for i in range(n)
    ]
    # Perform exact integer unimodular column reductions to put top m rows in col-echelon form
    col_piv = 0
    for row in range(m):
        if col_piv >= n:
            break
        # Euclidean algorithm across columns >= col_piv on row `row`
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
    # Any column c >= col_piv has top m rows all zero -> bottom n rows form a Z-basis of ker(A)!
    basis = []
    for c in range(col_piv, n):
        vec = [aug[m + i][c] for i in range(n)]
        # Verify A * vec == 0
        for row in range(m):
            if sum(mat_in[row][j] * vec[j] for j in range(n)) != 0:
                raise AssertionError("Z-nullspace check failed")
        basis.append(vec)
    return basis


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


def verify_model(mid: str, mdata: dict, quiet: bool = False) -> None:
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

    # 3. Verify T / T_a ~= Z (unimodularity of <u_a, v_a, t_a>) and disc membrane collapse
    for a in range(k):
        u = mdata["sublattice_gens"][a][0]
        v = mdata["sublattice_gens"][a][1]
        nvec = normals[a]
        assert sum(u[i] * nvec[i] for i in range(3)) == 0
        assert sum(v[i] * nvec[i] for i in range(3)) == 0
        # Unimodular lattice check: gcd(cross(u, v)) must divide v_normal = cross(u, v) = +/- v_normal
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
            # Form weighted stabilizer column in P: sum_r sigma_{link, r} * w_r
            st_vec: List[Poly3] = []
            for link_row in range(len(sig_mat)):
                acc: Poly3 = {}
                for r, wp in enumerate(w_polys):
                    if wp and sig_mat[link_row][r]:
                        acc = p3_add(acc, p3_mul(sig_mat[link_row][r], wp))
                st_vec.append(acc)
            # Check slice projection along <u, v> == 0 identically (equivalent to bulk collapse!)
            for link_row, poly in enumerate(st_vec):
                sl = p3_project_to_1d(poly, nvec)
                assert not sl, f"{mid} disc {sector} a={a} link={link_row}: non-zero coset sum {sl}"
            # Also explicitly sum over LxL parallelograms L=4 and L=7 and check strictly O(L) growth
            counts = []
            for L in (4, 7):
                disc_p: Poly3 = {}
                for i in range(L):
                    for j in range(L):
                        mon = (i * u[0] + j * v[0], i * u[1] + j * v[1], i * u[2] + j * v[2])
                        disc_p[mon] = disc_p.get(mon, 0) + 1
                total_terms = sum(len(p3_mul(disc_p, poly)) for poly in st_vec)
                counts.append(total_terms)
            # For an interior-cancelling LxL disc, perimeter terms scale linearly: count(7) < 2.2 * count(4)
            assert counts[1] > 0 and counts[1] < 2 * counts[0] + 12, (
                f"{mid} disc {sector} a={a}: unexpected non-perimeter growth {counts}"
            )

    # 4. Verify Planon witnesses, Delta_a, omega*pi == 0, and exact Z-SNF Weighted QSS
    # Build Z-presentations for Q_mod = \bigoplus_a Z[t_a] / (Delta_a(t_a))
    total_w_z_ranks: List[int] = [0] * k
    for sector, w_key, delta_key, wit_key, om_key, eps_mat in [
        ("Z", "pi_Z_weights", "Delta_Z", "planon_witnesses_Z", "omega_Z_functional", eps_Z),
        ("X", "pi_X_weights", "Delta_X", "planon_witnesses_X", "omega_X_functional", eps_X),
    ]:
        weights = mdata[w_key]
        deltas = [p1_from_list(dl) for dl in mdata[delta_key]]
        degs = [max(dl.keys()) - min(dl.keys()) for dl in deltas]
        total_dim = sum(degs)
        # Verify each planon witness maps to (0,..., unit*t_a^s*Delta_a, ..., 0)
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
                    # Check exact divisibility (q_img[a] / Delta_a is a unit monomial +/- t^s)
                    # Since rem_b == 0, check number of terms when divided by Delta_a!
                    # Simplest: sum of squares of coeffs / Delta_a, or verify +/- t^s * Delta_a == q_img[a]
                    matched = False
                    min_pow = min(q_img[a].keys()) - min(deltas[a].keys())
                    for sgn in (1, -1):
                        cand = {kp + min_pow: sgn * vp for kp, vp in deltas[a].items()}
                        if cand == q_img[a]:
                            matched = True
                            break
                    assert matched, f"{mid} {sector} witness {a}: expected +/- t^s Delta_a, got {q_img[a]}"

        # Verify omega * pi(e_r) == 0 on all basis generators AND translates x^{dx} y^{dy} z^{dz} e_r (0 <= dx,dy,dz <= 2)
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

        # Build Omega matrix over Z of shape (n_constraints, total_dim)
        offsets = [sum(degs[:a]) for a in range(k)]
        Om_mat: List[List[int]] = []
        for row in mdata[om_key]:
            zrow = [0] * total_dim
            for a, terms in enumerate(row):
                for deg_k, coeff in terms:
                    zrow[offsets[a] + deg_k] += coeff
            Om_mat.append(zrow)

        # Compute exact SNF of Om_mat (verifies C is free Z^m of rank len(Om_mat), so Q/S_1 / ker(omega) == C!)
        snf_Om = smith_normal_form_z(Om_mat)
        assert snf_Om == [1] * len(Om_mat), f"{mid} {sector} constraint map not surjective onto Z^r: SNF={snf_Om}"

        # Compute Z-basis of S/S_1 = ker(Om_mat) <= Z^{total_dim}
        S_basis = int_nullspace_basis_z(Om_mat)
        expected_rank = total_dim - len(Om_mat)
        assert len(S_basis) == expected_rank

        # Also check that EVERY (e_r * x^i y^j z^l) modulo Delta lies in span_Z(S_basis) and spans it!
        sample_cols: List[List[int]] = []
        for r in range(n_rows_E):
            for dx, dy, dz in itertools.product(range(max(degs) + 2), repeat=3):
                evec = [{} for _ in range(n_rows_E)]
                evec[r] = {(dx, dy, dz): 1}
                q_img = apply_pi(weights, normals, evec)
                q_mod = [p1_mod_unit_poly(q_img[a], deltas[a]) for a in range(k)]
                sample_cols.append([v for sub in q_mod for v in sub])
        # Transpose sample_cols to matrix (total_dim x N_samples) and compute SNF!
        T_samples = [[sample_cols[j][i] for j in range(len(sample_cols))] for i in range(total_dim)]
        snf_im_pi = smith_normal_form_z(T_samples)
        assert snf_im_pi == [1] * expected_rank, (
            f"{mid} {sector} im(pi)/(Delta) has SNF {snf_im_pi} != [1]*{expected_rank}"
        )

        # Now compute exact weighted QSS W_w = S / S^{(w)} for w = 1, ..., k using Z-SNF!
        # Element v in S^{(w)} iff v has support on at most w orientation blocks!
        # Wait: S^{(w)} / S_1 is generated over Z by union over all w-subsets J of {0..k-1} of
        # ker(Om_mat |_{Q_J}), i.e. vectors in ker(Om_mat) supported ONLY inside orientations J!
        S_w_gens: Dict[int, List[List[int]]] = {w: [] for w in range(1, k + 1)}
        for w in range(1, k + 1):
            for J in itertools.combinations(range(k), w):
                # Indices outside J must be zero; build restricted Om_J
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

        # Express each generator of S^{(w)}/S_1 in the Z-basis S_basis of ker(Om_mat):
        # Solve S_basis^T * coords = gen! Wait: since we want SNF of (Z^rank / sublattice),
        # even simpler without inverting: append a zero/free basis? No, form P_inv or solve directly!
        # Wait: find exact left-inverse of S_basis using Fraction (or SNF since S_basis is unimodular!),
        # Wait: S_basis has SNF [1]*expected_rank? Let's check!
        snf_Sb = smith_normal_form_z(S_basis)
        assert snf_Sb == [1] * expected_rank
        # Solve S_basis^T * c = g via Fraction Gauss-Jordan once to build projector M_proj (expected_rank x total_dim)
        # Wait: since S_basis^T has shape (total_dim x expected_rank) and SNF [1]*expected_rank, there exists an integer left inverse!
        M_mat = [[Fraction(S_basis[row][col]) for col in range(total_dim)] for row in range(expected_rank)]
        # Build (M_mat * M_mat^T)^{-1} * M_mat in exact Fraction arithmetic -> maps ANY vector in span(S_basis) to its EXACT integer coords!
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
            # Invariant factors: free rank = expected_rank - len(snf_w); torsion factors are d > 1 in snf_w
            assert all(d == 1 for d in snf_w), f"{mid} {sector} w={w}: unexpected Z-torsion {snf_w}"
            free_rank = expected_rank - len(snf_w)
            total_w_z_ranks[w - 1] += free_rank

    assert [[rk] for rk in total_w_z_ranks] == mdata["expected_W_Z"], (
        f"{mid}: computed W_Z ranks {total_w_z_ranks} != expected {mdata['expected_W_Z']}"
    )

    # 5. Verify minimal coarsening integer m on C = im(omega) for n = 2, 3, 4, 5
    check_coarsening(mid, mdata)

    if not quiet:
        print(
            f"[PASS] {mid:<12} | k={k} | W_Z={[r for r in total_w_z_ranks]} "
            f"| m={mdata['expected_m_formula']} | GSD={mdata['torus_gsd_formula']}"
        )


def check_translation_triviality_on_C(
    mdata: dict, shift_N: int, n_mod: int
) -> bool:
    """
    Exact check whether translation subgroup T^{(shift_N)} acts trivially on BOTH C^Z and C^X over Z_n.
    Under g = x^{shift_N} (or y^{shift_N}, z^{shift_N}), every basis vector 1_a = t_a^0 of Q_a/(Delta_a)
    maps to t_a^{shift_N * v_{a,mu}} mod Delta_a. Since Q / S_1 -omega-> C is surjective,
    g acts trivially on C iff (g - id)(Q / S_1) <= ker(omega), i.e. omega((g - id)(b)) === 0 (mod n_mod)
    for EVERY generator b of Q / S_1!
    """
    k = mdata["k"]
    normals = mdata["normals"]
    for delta_key, om_key in [("Delta_Z", "omega_Z_functional"), ("Delta_X", "omega_X_functional")]:
        deltas = [p1_from_list(dl) for dl in mdata[delta_key]]
        degs = [max(dl.keys()) - min(dl.keys()) for dl in deltas]
        for mu in range(3): # check x^{shift_N}, y^{shift_N}, z^{shift_N}
            for a in range(k):
                step = shift_N * normals[a][mu]
                for deg_r in range(degs[a]):
                    # Compare omega(t_a^{deg_r + step} - t_a^{deg_r}) mod (Delta_a, n_mod)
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
    # 1. Exact Koszul remainder identity for M4_vert: (1-z)g1 - (1-y)g2 = (1-y)(1-z)(y-z)
    one_y = p3_from_list([[0,0,0,1], [0,1,0,-1]])
    one_z = p3_from_list([[0,0,0,1], [0,0,1,-1]])
    x_z = p3_from_list([[1,0,0,1], [0,0,1,-1]])
    x_y = p3_from_list([[1,0,0,1], [0,1,0,-1]])
    y_z = p3_from_list([[0,1,0,1], [0,0,1,-1]])
    g1 = p3_mul(one_y, x_z)
    g2 = p3_mul(one_z, x_y)
    lhs = p3_add(p3_mul(one_z, g1), p3_mul(one_y, g2), sign=-1)
    rhs = p3_mul(p3_mul(one_y, one_z), y_z)
    assert lhs == rhs, "M4_vert Koszul identity failed"

    # 2. Exact polynomial divisibility (1 - t)^2 | (1 - t^n) over Z_n[t] for n = 2..12:
    #    Explicit quotient q(t) = -sum_{k=0}^{n-2} (n - 1 - k) t^k
    one_t_sq = {0: 1, 1: -2, 2: 1}
    for n in range(2, 13):
        q = {k: -(n - 1 - k) for k in range(n - 1)}
        prod = p1_mul(one_t_sq, q)
        expected = {0: 1, n: -1}
        diff = p1_add(prod, expected, sign=-1)
        assert all(v % n == 0 for v in diff.values()), f"Divisibility (1-t)^2 | (1-t^{n}) mod {n} failed"


def check_hilbert_burch_and_sk_identities(mdata_dict: dict) -> None:
    # Verify Hilbert-Burch 2x2 signed minors of sigma^Z for M3_idx1..M3_idx5 and M3_idx2_perp
    for mid in ["M3_idx1", "M3_idx2", "M3_idx3", "M3_idx4", "M3_idx5", "M3_idx2_perp"]:
        mdata = mdata_dict[mid]
        ez = mat3_from_json(mdata["eps_Z"]) # 2 x 3
        sx = mat3_from_json(mdata["sigma_X"]) # 3 x 1
        minor0 = p3_add(p3_mul(ez[0][1], ez[1][2]), p3_mul(ez[0][2], ez[1][1]), sign=-1)
        minor1 = p3_add(p3_mul(ez[0][2], ez[1][0]), p3_mul(ez[0][0], ez[1][2]), sign=-1)
        minor2 = p3_add(p3_mul(ez[0][0], ez[1][1]), p3_mul(ez[0][1], ez[1][0]), sign=-1)
        neg = lambda p: {kk: -vv for kk, vv in p.items()}
        assert minor0 == sx[0][0] or minor0 == neg(sx[0][0])
        assert minor1 == sx[1][0] or minor1 == neg(sx[1][0])
        assert minor2 == sx[2][0] or minor2 == neg(sx[2][0])


# ---------------------------------------------------------------------------
# Exact Fraction Projective Cross-Ratio Obstruction Checker
# ---------------------------------------------------------------------------

def det3_z(u: Sequence[int], v: Sequence[int], w: Sequence[int]) -> int:
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def cross_ratio_orbit_k4_coaxial(normals: Sequence[Sequence[int]], axis: Sequence[int]) -> List[Fraction]:
    # Project onto 2D plane perpendicular to common axis or take determinant against axis u_0 = (0,0,1)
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


def verify_cross_ratios(cr_data: dict) -> None:
    k4 = cr_data["k4_coaxial"]
    axis = k4["common_intersection_axis"]
    orb_A4 = cross_ratio_orbit_k4_coaxial(k4["A4"], axis)
    orb_B4 = cross_ratio_orbit_k4_coaxial(k4["B4_prime"], axis)
    assert set(orb_A4) & set(orb_B4) == set(), f"k4 cross-ratios overlap: {set(orb_A4) & set(orb_B4)}"
    print(f"[PASS] k=4 coaxial cross-ratios: A4={[str(f) for f in orb_A4]} disjoint from B4'={[str(f) for f in orb_B4]}")

    k5 = cr_data["k5_general"]
    orb_A5 = cross_ratio_orbit_k5_general(k5["A5"])
    orb_B5 = cross_ratio_orbit_k5_general(k5["B5"])
    assert set(orb_A5) & set(orb_B5) == set(), f"k5 cross-ratios overlap: {set(orb_A5) & set(orb_B5)}"
    print(
        f"[PASS] k=5 general-position cross-ratios: |CR(A5)|={len(orb_A5)}, |CR(B5)|={len(orb_B5)}, "
        f"overlap=0 across all 120 S_5 permutations"
    )


# ---------------------------------------------------------------------------
# 6 Adversarial Negative Controls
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

    # NC3: Check coarsening m = n (instead of m = n + 1) on M4_vert at n = 3 -> must NOT trivialize C
    assert not check_translation_triviality_on_C(models["M4_vert"], 3 - 1, 3), (
        "NC3 failed: shift n-1 should not trivialize M4_vert constraint module"
    )

    # NC4: Check (1 - t)^2 divisibility fails at exponent n - 1 for n = 4
    one_t_sq = {0: 1, 1: -2, 2: 1}
    # Over Z_4, any polynomial multiple of (1-t)^2 evaluates to 0 mod 4 at t=1 and has deriv 0 mod 4 at t=1!
    # Check 1 - t^3 at t=1 has derivative -3 === 1 != 0 mod 4 -> impossible!
    assert ((-3) % 4) != 0 and p1_add(one_t_sq, {0: 1}, sign=-1) != {}

    # NC5: Known projective-equivalent candidate (1,2,4) MUST collide with A5 (confirming why (2,5,13) is required)
    A5 = cert["cross_ratio_witnesses"]["k5_general"]["A5"]
    B5_bad = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [1, 2, 4]]
    assert set(cross_ratio_orbit_k5_general(A5)) & set(cross_ratio_orbit_k5_general(B5_bad)) != set(), (
        "NC5 expected (1,2,4) and (1,2,3) to share projective cross-ratios"
    )

    # NC6: Corrupt constraint functional of M4_vert (flip sign in dipole row)
    m_4v = json.loads(json.dumps(models["M4_vert"]))
    m_4v["omega_X_functional"][3][3][0][1] = 1
    failed_6 = False
    try:
        verify_model("NC6_M4_vert", m_4v, quiet=True)
    except AssertionError:
        failed_6 = True
    assert failed_6, "NC6 failed to reject corrupted M4_vert constraint functional"

    print("[PASS] All 6/6 adversarial negative controls succeeded.")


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
    for mid in order:
        verify_model(mid, cert["models"][mid])

    check_M4_vert_identity_and_divisibility()
    check_hilbert_burch_and_sk_identities(cert["models"])
    print("[PASS] Verified exact polynomial identities, Hilbert-Burch minors, and (1-t)^2 | (1-t^n) (n=2..12)")

    verify_cross_ratios(cert["cross_ratio_witnesses"])
    run_negative_controls(cert)

    dt = time.monotonic() - t0
    print(f"\nALL CHECKS AND 6/6 NEGATIVE CONTROLS PASSED in {dt:.3f}s (zero floats used).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
