# PC-4935: $k$-Planar $\mathbb{Z}_n$ X-Cube Models — Exact Counterexamples, $O(n)$ Coarsening, Stacked Kagome $p$-Modularity, and Conditional Projective Obstructions

Machine-verifiable proof package for **Physics Commons problem `PC-4935`** (*Foliated p-modularity, geometric uniqueness, and weighted QSS of k-planar X-cube models*).

## Main Results (`partial result`)

1. **Literal Disproof of Question 3 (Weighted-QSS Universality, Eq. (91) of Wickenden et al., `arXiv:2412.14320v2`) for all $n \ge 2$:**
   - **Sublattice-Index Tower ($\mathcal{M}_{3,\mathrm{idx}\,D}$, $D \ge 1$, point intersection):** Gauging cubic-vertex planar symmetries with normals $(1,0,0), (1,D,0), (0,0,1)$ ($\det = D$) yields exact weighted QSS $\mathcal{W}(\mathcal{M}_{3,\mathrm{idx}\,D}) = (\mathbb{Z}_n^{2D+1}, \mathbb{Z}_n, 0)$ (and $(\mathbb{Z}_n^5, \mathbb{Z}_n, 0)$ for the mutually orthogonal $45^\circ$-rotated triple $\mathcal{M}_{3,\mathrm{idx2}}^\perp$ with normals $(1,1,0),(1,-1,0),(0,0,1)$), violating $(\mathbb{Z}_n^3, \mathbb{Z}_n, 0)$ for all $D \ge 2$ and all $n \ge 2$. These constructions satisfy **extra global planar symmetry relations beyond $\mathcal{S}_{a_i} = \mathcal{S}_{a_j}$**—specifically $D$ mod-$D$ sublattice residue relations $\prod_k \mathcal{S}_{1,\, r+Dk} = \prod_k \mathcal{S}_{2,\, r+Dk}$ (parity mod 2 for $\mathcal{M}_{3,\mathrm{idx2}}^\perp$)—refuting the literal Eq. (91) hypothesis rather than generic-shift models with no extra relations. We also include and prove the general rectangular torus GSD formula $\mathrm{GSD}(X,Y,Z) = n^{2m-1} d^{2h-1}$ ($h=\gcd(D,X)$, $r=\gcd(Y,X/h)$, $d=\gcd(n,Y/r)$, $m=X+Z+h(r-1)$) for all $n \ge 2$ (crediting Xinglang Zhang & Zhiqing Cui, `physics-commons#1986`).
   - **Coincident-Intersection Dipolar Models with $O(n)$ Coarsening ($\mathcal{M}_{4,\mathrm{vert}}$ and $\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}$):** Vertex-gauged self-dual Koszul CSS models on $\mathbb{Z}^3$ with quadrupolar planons $\Delta_a = (1 - t_a)^2$, Prop. B.3 trivial-action coarsening integer $m = n + 1$ ($O(n)$ in qudit dimension, answering Wickenden et al. Sec. VI), and weighted QSS $\mathcal{W}(\mathcal{M}_{4,\mathrm{vert}}) = (\mathbb{Z}_n^8, \mathbb{Z}_n^2, \mathbb{Z}_n^2, 0)$ and $\mathcal{W}(\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}) = (\mathbb{Z}_n^6, \mathbb{Z}_n^2, 0)$. These obey site-by-site **first-moment ($\mathbb{Z}_n$ dipole) global relations** ($x+y+z-w = 0$ and $x+y-w = 0$) beyond $\mathcal{S}_{a_i} = \mathcal{S}_{a_j}$.

2. **Literal Disproof & Conditional Projective Obstruction for Question 2 (Geometric Uniqueness) for all $n \ge 2$:**
   - Fails literally by $\mathcal{W}$ separation between models sharing identical $(n, k)$ and point/line triple-intersection types.
   - Inside generic-shift cellulations without extra planar relations, we adopt the phase-invariant quotient-sector invariant $I_H = S/(P + K_H)$ (`physics-commons#1986`, citing `arXiv:2412.14320v2` and `arXiv:1806.08625`), proving $\mathcal{O}(\mathcal{M}) = \{H \in \mathbb{RP}^2 : I_H \neq 0\}$ is invariant modulo $\mathrm{PGL}_3(\mathbb{R})$ under FDLU + coarse-graining + arbitrary decoupled 2D layers + $\mathrm{GL}_3(\mathbb{R})$ lattice maps. Under conditional hypotheses (H1)–(H3), this yields disjoint ordered projective-frame and exact rational cross-ratio obstructions at $k = 5$ general position ($\mathcal{A}_5$ vs $\mathcal{B}_5$: `0/120` ordered-frame matches, self-matches `(2,1)`) and, framed strictly as an $\mathbb{RP}^1$ projective obstruction modulo vertical subdivision/conditional base assumptions, at $k = 4$ coaxial ($\mathcal{A}_4$ vs $\mathcal{B}_4'$: `0/24` matches, self-matches `(8,4)`).

3. **Positive Exact Resolution for the $\mathbb{Z}_n$ Stacked Kagome X-Cube Model ($\mathcal{M}_{4,\mathrm{SK}}$, $k = 4$):**
   - Full elementary proof over $\mathbb{Z}_n[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ for all $n \ge 2$ (using complementary maximal minors + regular pair $(F, G)$ for $\ker\epsilon = \mathrm{im}\,\sigma$ and the repaired 4th-component $(1-z)D(z)a$ normal form for $\ker\pi^Z = \mathrm{im}\,\epsilon^Z$ from `#1986`), explicit $3 \times 9$ and $6 \times 9$ stabilizer matrices, exact 2D-disc ribbon-endpoint planon identification across all 8 discs, confirmation of $\omega_{4\mathrm{XC}}$ and $\mathcal{W}_{\mathrm{SK}} = (\mathbb{Z}_n^4, \mathbb{Z}_n, \mathbb{Z}_n, 0)$, Proposition B.3 foliation at $m = 2$, and finite-torus $\log_p\mathrm{GSD}(L) = 8L - 3$.

## Summary Table

| Model | $k$ | Triple intersection | Planon $\Delta_a$ | Min RG $m$ (Prop. B.3) | Constraint $C$ | Weighted QSS $\mathcal{W}$ | Torus GSD (general $n$ / prime $p$) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $\mathcal{M}_{4,\mathrm{SK}}$ | 4 | 1 line, 3 points | $1 - t_a$ | $2$ | $\mathbb{Z}_n^4$ | $(\mathbb{Z}_n^4, \mathbb{Z}_n, \mathbb{Z}_n, 0)$ | $\log_p \mathrm{GSD}(L) = 8L - 3$ |
| $\mathcal{M}_{3,\mathrm{idx}\,D}$ ($D \ge 1$) | 3 | point ($\det = D$) | $1 - t_{1,2}^D,\; 1 - t_3$ | $D + 1$ | $\mathbb{Z}_n^{2D+1}$ | $(\mathbb{Z}_n^{2D+1}, \mathbb{Z}_n, 0)$ | $\mathrm{GSD}(X,Y,Z) = n^{2m-1} d^{2h-1}$; cubic prime $p$: $6L-(2g+1)$ ($p\nmid g$), else $6L-2$ |
| $\mathcal{M}_{3,\mathrm{idx2}}^\perp$ | 3 | orthogonal point ($\det = -2$) | $1 - t_{1,2}^2,\; 1 - t_3$ | $3$ | $\mathbb{Z}_n^5$ | $(\mathbb{Z}_n^5, \mathbb{Z}_n, 0)$ | $\mathrm{GSD}(L) = n^{6L-2g-1}\gcd(n,g)^{2g-1}$ ($g=\gcd(2,L)$) |
| $\mathcal{M}_{4,\mathrm{vert}}$ | 4 | all 4 points ($\det = 1$) | $(1 - t_a)^2$ | $n + 1$ | $\mathbb{Z}_n^8$ | $(\mathbb{Z}_n^8, \mathbb{Z}_n^2, \mathbb{Z}_n^2, 0)$ | $\log_p \mathrm{GSD}(L) = 8L - 6$ |
| $\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}$ | 3 | line | $(1 - t_a)^2$ | $n + 1$ | $\mathbb{Z}_n^6$ | $(\mathbb{Z}_n^6, \mathbb{Z}_n^2, 0)$ | $\log_p \mathrm{GSD}(L) = 6L - 4$ |

## Quick Verification

1. **Zero-float Python 3 standard-library checker:**
   ```bash
   python3 -I -B verify.py
   ```
2. **Independent SymPy + NumPy cross-check:**
   ```bash
   python3 -I -B independent_check.py
   ```
Combined verbatim output is recorded in `check_output.txt`.

## Repository Contents

- `submission/certificate.json`: Exact integer Laurent-polynomial complexes ($P, G, E, Q, C$), 2D-disc membrane generators, planon witnesses, torus GSD formulas, and rational projective witness tuples.
- `verify.py`: Zero-float pure-Python standard-library verifier including exact $\mathbb{Z}$-Smith Normal Form QSS computation, exact 58-disc ribbon-endpoint decomposition, parsed `torus_gsd_formula` verification against small $\mathbb{F}_p$ tori, Stacked Kagome complementary minors & regular pair $(F, G)$, ordered projective-frame counts, and adversarial negative controls (covering all `#1986` mutations).
- `independent_check.py`: Independent SymPy/NumPy cross-check of Gröbner ideal intersections over $\mathbb{Q}$ and $\mathbb{F}_2$, explicit finite-torus CSS parity-check matrices and parsed `torus_gsd_formula` checks ($p=2,3,5$; $L=2,3,4$), general rectangular torus GSD checks across prime & composite $n$ (`536+` cases including `(6,6,6), D=6, n=5,8,9,12`), SymPy 58-disc ribbon-endpoint and `Delta` checks, and random $\mathrm{GL}_3(\mathbb{Q})$ cross-ratio & projective-frame checks.
- `check_output.txt`: Verbatim execution output of both verification scripts.
- `proof.md`: Complete self-contained mathematical manuscript and proofs.
- `log.md`: Chronological research, revision, and verification log.
- `trace/`: Genuine chronological redacted trajectory log (`trace.jsonl` and `README.md`).
- `LICENSE`: Apache-2.0 (code) and CC BY 4.0 (text/data).

## References

- E. Wickenden, M. Qi, A. Dua, and M. Hermele, *Planon-modular fracton orders*, Phys. Rev. B **112**, 115129 (2025), https://arxiv.org/abs/2412.14320
- S. Vijay, J. Haah, and L. Fu, *Fracton topological order, generalized lattice gauge theory, and duality*, Phys. Rev. B **94**, 235157 (2016), https://arxiv.org/abs/1603.04442
- K. Slagle and Y. B. Kim, *X-cube model on generic lattices: Fracton phases and geometric order*, Phys. Rev. B **97**, 165106 (2018), https://arxiv.org/abs/1712.04511
- W. Shirley, K. Slagle, and X. Chen, *Fractional excitations in foliated fracton phases*, Ann. Phys. **410**, 167922 (2019), https://arxiv.org/abs/1806.08625
- W. Shirley, K. Slagle, and X. Chen, *Foliated fracton order from gauging subsystem symmetries*, SciPost Phys. **6**, 041 (2019), https://arxiv.org/abs/1806.08679
- J. Haah, *Commuting Pauli Hamiltonians as maps between free modules*, Commun. Math. Phys. **324**, 351–399 (2013), https://arxiv.org/abs/1204.1063
- Y. Xue, P. Gorantla, and Z.-X. Luo, *Entanglement renormalization of fractonic anisotropic $\mathbb{Z}_N$ Laplacian models*, https://arxiv.org/abs/2409.18206
- X. Zhang and Z. Cui, *Community review of #886*, OpenRSI Physics Commons `#1986` (2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/1986
- OpenRSI Physics Commons `#1593`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1593
