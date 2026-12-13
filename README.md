# PC-4935: $k$-Planar $\mathbb{Z}_n$ X-Cube Models — Exact Counterexamples, $O(n)$ Coarsening, and Stacked Kagome $p$-Modularity

Machine-verifiable proof package for **Physics Commons problem `PC-4935`** (*Foliated p-modularity, geometric uniqueness, and weighted QSS of k-planar X-cube models*).

## Main Results (`partial result`)

1. **Unconditional Disproof of Question 3 (Weighted-QSS Universality, Eq. (97) of Wickenden et al. 2025) for all $n \ge 2$:**
   - **Sublattice-Index Tower ($\mathcal{M}_{3,\mathrm{idx}\,D}$, $D \ge 1$, point intersection):** Gauging cubic-vertex planar symmetries with normals $(1,0,0), (1,D,0), (0,0,1)$ ($\det = D$) yields exact weighted QSS $\mathcal{W}(\mathcal{M}_{3,\mathrm{idx}\,D}) = (\mathbb{Z}_n^{2D+1}, \mathbb{Z}_n, 0)$ (and $(\mathbb{Z}_n^5, \mathbb{Z}_n, 0)$ for the mutually orthogonal $45^\circ$-rotated triple $\mathcal{M}_{3,\mathrm{idx2}}^\perp$ with normals $(1,1,0),(1,-1,0),(0,0,1)$), violating $(\mathbb{Z}_n^3, \mathbb{Z}_n, 0)$ for all $D \ge 2$ and all $n \ge 2$.
   - **Coincident-Intersection Dipolar Models with $O(n)$ Coarsening ($\mathcal{M}_{4,\mathrm{vert}}$ and $\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}$):** Vertex-gauged self-dual Koszul CSS models on $\mathbb{Z}^3$ with quadrupolar planons $\Delta_a = (1 - t_a)^2$, minimal RG coarsening integer $m = n + 1$ (answering Wickenden et al. Sec. VI on new $O(n)$-coarsening $p$-modular orders beyond the 7-planar FCC model), and weighted QSS $\mathcal{W}(\mathcal{M}_{4,\mathrm{vert}}) = (\mathbb{Z}_n^8, \mathbb{Z}_n^2, \mathbb{Z}_n^2, 0)$ and $\mathcal{W}(\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}) = (\mathbb{Z}_n^6, \mathbb{Z}_n^2, 0)$.

2. **Unconditional Disproof of Question 2 (Geometric Uniqueness) for all $n \ge 2$:**
   - Already disproved by $\mathcal{W}$ between models sharing identical $(n, k)$ and point/line triple-intersection types.
   - Holds **even inside the generic-shift polyhedral 3-cell subfamily $\mathcal{F}_{\mathrm{cell}}$** and **even modulo arbitrary $\mathrm{GL}_3(\mathbb{R})$ deformable-lattice linear maps + coarsening + FDLU + decoupled 2D layers**, proved via a universal $X$-sector conservation law $c_1 = \dots = c_k$ and completely disjoint exact rational `Fraction` cross-ratio sets at $k = 4$ coaxial ($\mathcal{A}_4$ vs $\mathcal{B}_4'$) and $k = 5$ general position ($\mathcal{A}_5$ vs $\mathcal{B}_5$).

3. **Positive Exact Resolution for the $\mathbb{Z}_n$ Stacked Kagome X-Cube Model ($\mathcal{M}_{4,\mathrm{SK}}$, $k = 4$):**
   - Full elementary proof (without Gröbner black boxes) over $\mathbb{Z}_n[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ for all $n \ge 2$, explicit $3 \times 9$ and $6 \times 9$ stabilizer matrices, exact 2D-disc membrane braiding, confirmation of $\omega_{4\mathrm{XC}}$ and $\mathcal{W}_{\mathrm{SK}} = (\mathbb{Z}_n^4, \mathbb{Z}_n, \mathbb{Z}_n, 0)$, Proposition B.3 foliation at $m = 2$, and finite-torus $\log_p\mathrm{GSD}(L) = 8L - 3$.

## Summary Table

| Model | $k$ | Triple intersection | Planon $\Delta_a$ | Min RG $m$ | Constraint $C$ | Weighted QSS $\mathcal{W}$ | Torus $\log_p \mathrm{GSD}(L)$ (prime $p$) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $\mathcal{M}_{4,\mathrm{SK}}$ | 4 | 1 line, 3 points | $1 - t_a$ | $2$ | $\mathbb{Z}_n^4$ | $(\mathbb{Z}_n^4, \mathbb{Z}_n, \mathbb{Z}_n, 0)$ | $8L - 3$ |
| $\mathcal{M}_{3,\mathrm{idx}\,D}$ ($D \ge 1$) | 3 | point ($\det = D$) | $1 - t_{1,2}^D,\; 1 - t_3$ | $D + 1$ | $\mathbb{Z}_n^{2D+1}$ | $(\mathbb{Z}_n^{2D+1}, \mathbb{Z}_n, 0)$ | $6L - (2\gcd(D,L)+1)$ ($p \nmid g$), else $6L - 2$ |
| $\mathcal{M}_{3,\mathrm{idx2}}^\perp$ | 3 | orthogonal point ($\det = -2$) | $1 - t_{1,2}^2,\; 1 - t_3$ | $3$ | $\mathbb{Z}_n^5$ | $(\mathbb{Z}_n^5, \mathbb{Z}_n, 0)$ | $6L - (2\gcd(2,L)+1)$ ($p \neq 2$ or $2 \nmid L$), else $6L - 2$ |
| $\mathcal{M}_{4,\mathrm{vert}}$ | 4 | all 4 points ($\det = 1$) | $(1 - t_a)^2$ | $n + 1$ | $\mathbb{Z}_n^8$ | $(\mathbb{Z}_n^8, \mathbb{Z}_n^2, \mathbb{Z}_n^2, 0)$ | $8L - 6$ |
| $\mathcal{M}_{3,\mathrm{vert}}^{\mathrm{line}}$ | 3 | line | $(1 - t_a)^2$ | $n + 1$ | $\mathbb{Z}_n^6$ | $(\mathbb{Z}_n^6, \mathbb{Z}_n^2, 0)$ | $6L - 4$ |

## Quick Verification

1. **Zero-float Python 3 standard-library checker (~0.12 s):**
   ```bash
   python3 -I -B verify.py
   ```
2. **Independent SymPy + NumPy Gröbner, finite-torus CSS GSD, and $\mathrm{GL}_3(\mathbb{Q})$ cross-ratio check (~0.5 s):**
   ```bash
   python3 -I -B independent_check.py
   ```
Combined verbatim output is recorded in `check_output.txt`.

## Repository Contents

- `submission/certificate.json`: Exact integer Laurent-polynomial certificates ($P, G, E, Q, C$), 2D-disc membrane braiding generators, planon witnesses, and rational cross-ratio witness tuples.
- `verify.py`: Zero-float pure-Python standard-library verifier including exact $\mathbb{Z}$-Smith Normal Form QSS computation and 6/6 adversarial negative controls.
- `independent_check.py`: Independent SymPy/NumPy cross-check of Gröbner ideal intersections over $\mathbb{Q}$ and $\mathbb{F}_2$, explicit finite-torus CSS parity-check matrices and GSDs ($p=2,3,5$; $L=2,3,4$), and random $\mathrm{GL}_3(\mathbb{Q})$ cross-ratio checks.
- `check_output.txt`: Verbatim execution output of both verification scripts.
- `proof.md`: Complete self-contained mathematical manuscript and proofs.
- `log.md`: Chronological research and verification log.
- `trace/`: Redacted trajectory log (`trace.jsonl` and `README.md`).
- `LICENSE`: Apache-2.0 (code) and CC BY 4.0 (text/data).

## References

- E. Wickenden, M. Qi, A. Dua, and M. Hermele, *Planon-modular fracton orders*, Phys. Rev. B **112**, 115129 (2025), https://arxiv.org/abs/2412.14320
- S. Vijay, J. Haah, and L. Fu, *Fracton topological order, generalized lattice gauge theory, and duality*, Phys. Rev. B **94**, 235157 (2016), https://arxiv.org/abs/1603.04442
- K. Slagle and Y. B. Kim, *X-cube model on generic lattices: Fracton phases and geometric order*, Phys. Rev. B **97**, 165106 (2018), https://arxiv.org/abs/1712.04511
- W. Shirley, K. Slagle, and X. Chen, *Fractional excitations in foliated fracton phases*, Ann. Phys. **410**, 167922 (2019), https://arxiv.org/abs/1806.08625
- W. Shirley, K. Slagle, and X. Chen, *Foliated fracton order from gauging subsystem symmetries*, SciPost Phys. **6**, 041 (2019), https://arxiv.org/abs/1806.08679
- J. Haah, *Commuting Pauli Hamiltonians as maps between free modules*, Commun. Math. Phys. **324**, 351–399 (2013), https://arxiv.org/abs/1204.1063
- Y. Xue, P. Gorantla, and Z.-X. Luo, *Entanglement renormalization of fractonic anisotropic $\mathbb{Z}_N$ Laplacian models*, https://arxiv.org/abs/2409.18206
