# Research and Verification Log — Physics Commons `PC-4935`

All computational steps, algebraic derivations, review repairs, and verification runs for Physics Commons `PC-4935` (*Foliated p-modularity, geometric uniqueness, and weighted QSS of k-planar X-cube models*), recorded chronologically.

## 1. Duplicate Check and Literature Inspection (2026-12-13)

- **Duplicate check:** Queried `OpenRSI-Foundation/physics-commons` via GitHub CLI (`--state all --search "PC-4935"` and `"4935"`) and cross-checked `commons_contributions.json`: confirmed `0` existing solution issues and `0` recorded contributions for `PC-4935` at submission time.
- **Source verification:** Opened and read all primary literature sources (`arXiv:2412.14320v2` Sections II, III, IV, V.1, V.3–V.6, VI, and Appendix B; `arXiv:1806.08679` Sections 3–4.1; `arXiv:1806.08625` Sections 5.3–5.7; `arXiv:1712.04511`; `arXiv:1603.04442`; `arXiv:1204.1063`; `arXiv:2409.18206`).

## 2. Algebraic Derivations and Initial Diagnostic Fixes (2026-12-13)

- **Gauging correspondence in Haah's polynomial formalism:** Mapped planar symmetry kernels $\bigcap_{a=1}^k \mathfrak{p}_a$ in $R = \mathbb{Z}_n[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ to minimal couplings $\sigma^X$ and Koszul/Hilbert–Burch flux syzygies $\sigma^Z$.
- **Catching $k = 4$ vertex-gauged collapse ($\mathcal{M}_{4,\mathrm{vert}}$):** Observed $(1-z)g_1 - (1-y)g_2 = (1-y)(1-z)(y-z)$, collapsing the 3-generator ideal to a coprime 2-generator Koszul complete intersection $(g_1, g_2)$ over $\mathbb{Z}$ and $\mathbb{Z}_n$ for every $n \ge 2$, with quadrupolar elementary planons $\Delta_a = (1 - t_a)^2$, dipole constraint $c'_x + c'_y + c'_z - c'_w = 0$, $\mathcal{W} = (\mathbb{Z}_n^8, \mathbb{Z}_n^2, \mathbb{Z}_n^2, 0)$, and Prop. B.3 trivial-action coarsening $m = n + 1$ ($O(n)$).
- **Catching and fixing $\pi_2^Z$ and $\mathbb{Z}$-SNF torsion in $\mathcal{M}_{3,\mathrm{idx2}}^\perp$:** Fixed sign $-t_2$ in $\pi_2^Z$ and replaced index-2 constraint rows with a primitive $\mathbb{Z}$-basis restoring SNF `[1, 1]` and `[1, 1, 1]` uniformly for all $n \ge 2$ (including $n = 2$).
- **Catching antipode $\Phi_D(\bar{x})$ in `M3_idxD` disc sums and `step = 0` overwrite in `verify.py`:** Fixed `step = 0` dict-literal overwrite in `check_translation_triviality_on_C` and missing antipode $x \mapsto x^{-1}$ in `disc_generators_Z`.
- **Catching $S_5$ projective equivalence of $(1,2,3)$ vs $(1,2,4)$:** Replaced $(1,2,4)$ with $\mathcal{B}_5 = (2,5,13)$, verified to have zero cross-ratio intersection across all 120 $S_5$ permutations and 50 random $\mathrm{GL}_3(\mathbb{Q})$ maps.
- **Fixing negative-exponent shifting in `independent_check.py`:** Replaced global $(xyz)^6$ shift in `clear_denoms` with minimal-exponent shifting so affine ideals match identically over $\mathbb{Q}$ and $\mathbb{F}_2$.

## 3. Revision & Repairs Addressing `#886` and Community Review `#1986` (2026-12-17)

Following maintainer review comments (`#886`) and community review `#1986` (Xinglang Zhang & Zhiqing Cui):
- **Citation & notation fixes:** Corrected `arXiv:2412.14320v2` equation references from `(61)/(97)` to `Eq. (55)/(91)` (confirmed directly against `arXiv:2412.14320v2` PDF/TeX source); fixed Theorem 2(1) terminal arrow (`... -> R^2 -> coker M_D^T -> 0`), $\sigma^Z_D = \overline{M_D}$, 0-indexed $E^Z$ identity `-(x-1) col_1 - (y-1) col_2 = (0, g_{1,D})^T`, and Theorem 3 weight-2 generators `d_x + d_w, d_y + d_w, d_z + d_w`.
- **Theorem 1 ($\mathcal{M}_{4,\mathrm{SK}}$) repairs:**
  - Deleted scratchpad lines 61–74 in `proof.md`, retaining the clean identity $\mathbf{f} = h_0(x)(u_3 - (x-1)u_2)$ in Step 3.
  - Replaced Step 2 ($\ker\epsilon = \mathrm{im}\,\sigma$ for all $n \ge 2$) with `#1986`'s complementary maximal minors + regular pair $(F, G)$ proof ($F = (x-1)(y-1)(x-y)$, $G = (1-z)^3[(x-1) + (y-1)^2]$; all 84 complementary $3\times 3$ and $6\times 6$ minors verified identically over $\mathbb{Z}[x^{\pm 1},y^{\pm 1},z^{\pm 1}]$).
  - Repaired Step 4 ($\ker\pi^Z = \mathrm{im}\,\epsilon^Z$) fixing `#1986`'s $(1-z)a$ counterexample via the normal form $A(x)a + B(y)b + C(x)c + (1-z)D(z)a$ killed sequentially by $\pi_{1,2,3}^Z$ and $\pi_4^Z$ (Lemma 1.1).
  - Added `#1986`'s ribbon-endpoint decomposition proof identifying membrane boundary loops with primitive planon transporters.
- **Extra global relations & rectangular torus GSD (Theorems 2 & 3):** Explicitly stated the mod-$D$ sublattice residue relations (parity mod $2$ for $\mathcal{M}_{3,\mathrm{idx2}}^\perp$) and site-by-site $\mathbb{Z}_n$ first-moment dipole relations beyond $\mathcal{S}_{a_i} = \mathcal{S}_{a_j}$, clarified Prop. B.3 $m = n + 1$ minimality, and proved `#1986`'s general rectangular torus GSD formula $\mathrm{GSD}(X,Y,Z) = n^{2m-1} d^{2h-1}$ for all $n \ge 2$ (including mixed $\gcd(D,L)$ when $p \mid g$).
- **Theorem 4 — Option B (Conditional Projective Obstruction):** Retracted the flawed unconditional $b_c$ immobility argument and retracted the error claiming coaxial 4-tuples form bounded polyhedral 3-cells. Adopted `#1986`'s phase-invariant quotient-sector invariant $I_H = S / (P + K_H)$, proved $\mathrm{PGL}_3(\mathbb{R})$-invariance of $\{H \in \mathbb{RP}^2 : I_H \neq 0\}$ under FDLU + coarse-graining + arbitrary decoupled 2D layers + $\mathrm{GL}_3(\mathbb{R})$ maps, stated explicit conditional hypotheses (H1)–(H3), established (H3) for $\mathcal{A}_5$ vs $\mathcal{B}_5$ (noting `#1593` §§4–7 as cited in `#1986` for (H1)–(H2)), and framed coaxial $\mathcal{A}_4$ vs $\mathcal{B}_4'$ strictly as an $\mathbb{RP}^1$ projective obstruction modulo vertical subdivisions/conditional assumptions.
- **Verifier & trace strengthening:**
  - Upgraded `verify.py` and `independent_check.py` with the 58-disc ribbon-endpoint test, AST-parsed `torus_gsd_formula` validation against exact finite-torus GSDs, `M4_SK` 84-minor and regular-pair checks, 536 prime/composite rectangular torus checks (including `(6,6,6), D=6, n=5,8,9,12`), ordered projective-frame counts (`0/24` with self `(8,4)` and `0/120` with self `(2,1)`), and 9/9 negative controls covering all 3 `#1986` mutations (`disc`, `gsd`, `delta`).
  - Replaced the 8-line retrospective summary in `trace/trace.jsonl` with a chronological, strictly redacted execution trace extracted from the Dec 13 creation session transcript and Dec 17 revision/verification outputs.

## 4. Final Verification Summary (2026-12-17)

- `python3 -I -B verify.py`: Passed in `0.549s` (zero floats used; 9/9 models, 58/58 disc ribbon endpoints, `M4_SK` 84 complementary minors & regular pair `(F, G)`, parsed `torus_gsd_formula` vs $\mathbb{F}_p$ tori, ordered projective frames, cross-ratios, and 9/9 adversarial negative controls).
- `python3 -I -B independent_check.py`: Passed in `12.820s` (SymPy Gröbner over $\mathbb{Q}$ and $\mathbb{F}_2$, SymPy `M4_SK` & 58-disc ribbon-endpoint & `Delta` checks, finite-torus CSS GSDs vs parsed `torus_gsd_formula` for $p \in \{2,3,5\}, L \in \{2,3,4\}$, 536 prime/composite rectangular torus checks, and 50 random $\mathrm{GL}_3(\mathbb{Q})$ + ordered projective-frame checks).
- External mutation tests (`disc`, `gsd`, `delta` from `#1986`): Both `verify.py` and `independent_check.py` exit non-zero (`rc = 1`) on all 3 mutations (`6/6` rejections).
- Verbatim verification output recorded in `check_output.txt`.
