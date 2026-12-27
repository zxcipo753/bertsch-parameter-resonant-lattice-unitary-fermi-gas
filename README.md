# The Bertsch parameter for a family of resonant lattice Fermi gases

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py)

## Statement

Let $N=2m$ with exactly $m$ fermions of each spin in a periodic cubic lattice of side $L$, where $1\le m\le L^3$. Set $\rho=N/L^3$. The three coefficients $a_j$ vary independently in $[0,1]$. For $q_j=\sin^2(k_j/2)$, the dispersion and on-site attraction are fixed by

$$
\varepsilon_a(k)=4\sum_{j=1}^3(q_j+a_j q_j^2),\qquad
g_a^{-1}=\int_{[-\pi,\pi]^3}\frac{d^3k}{(2\pi)^3\,2\varepsilon_a(k)}.
$$

Every finite box uses this integral coupling. Theorem 1.1 proves that the ground energy $E_a$ of the kinetic operator with dispersion $\varepsilon_a$ and interaction $-g_a\sum_x n_{x\uparrow}n_{x\downarrow}$ satisfies

$$
\lim_{\substack{N\to\infty\\ \rho\to0}}\ 
\sup_{a\in[0,1]^3}\left|\frac{E_a}{(3/5)N(3\pi^2\rho)^{2/3}}-\xi\right|=0,
\qquad 0.2067<\xi<0.591 .
$$

The two limits are joint at arbitrary relative rates. The regulator can change in every box. The fixed-population limit in equation (1.4) is taken before the infimum over balanced populations.

Identification with a specified self-adjoint continuum many-contact Hamiltonian, universality outside the stated family and the exact physical Bertsch parameter remain open.

## Reading the proof

Sections 2 and 3 derive the lower and upper bounds separately. Section 4 localizes the particles without separating coincident pairs. Sections 5 through 7 use spin reflection positivity to select a balanced ground matrix, remove simultaneous near contacts and compare different meshes. Section 8 uses ordinary exchange of spin labels to balance eight copies of a cube. Appendix A treats derivative estimates for trial states. Appendix B gives the rational interval calculations.

## Reproduction

Run these commands from the directory containing the manuscript. The verifier uses only the Python standard library. Enable assertions and use Python 3.8 or later.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -B verify.py
/opt/homebrew/bin/tectonic main.tex
```

The manifest covers the six other files, including the hidden metadata file. Check the supplied files before rebuilding because PDF creation timestamps can change the PDF digest.

| Routine | Scope |
| --- | --- |
| `twisted` | Null direction, derivatives and 765 nonempty support restrictions on separately tuned eight-mode grids. These grids are auxiliary tests only. |
| `overlaps` | Pair multiplicity for momentum Slater states in the 1+1, 2+1 and 2+2 sectors. |
| `pauli` | Exact positive-semidefinite tests in 25 spin sectors for two weights on four orbitals. |
| `projected` | Direct comparison of the canonical formulas with fermionic matrix elements for five populations on eight orbitals. |
| `lower_constant` | Rational series bounds for the lower root and its power. |
| `upper_constant` | Outward-rounded integration on 40,000 intervals for the gap and number integrals. |
| `exterior` | The exterior-power inequality for one positive matrix of order four, four sites and four populations. |
| `one_contact` | The square completion and reciprocal subtraction for eight total momenta on a finite group. |
| `partition_check` | A discrete one-axis partition at coincidences and the signed hopping identity for two coefficients. |

The two constant routines enclose variational constants. The finite examples test identities. The script does not estimate the many-body limit, prove compactness or verify the full analytic argument.

## Citation

[Citation metadata](CITATION.cff) accompanies the verification software. The [repository address](https://github.com/zxcipo753/bertsch-parameter-resonant-lattice-unitary-fermi-gas) is recorded in both metadata files.

## Lean 4 companion archive (partial formalization)

Version `1.0.1` adds the Stage-1 Lean 4 companion archive `bertsch-lattice-fermi-gas-lean4-v101.tar.gz`, verified across four independent kernel gates without custom axioms (71 audited root declarations; see `SCOPE.md` inside the archive). The joint dilute limit and unconditional physical interval transfer remain outside the Lean kernel.
