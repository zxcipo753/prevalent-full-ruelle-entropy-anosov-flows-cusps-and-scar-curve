# Prevalent Full Ruelle Entropy for General Anosov Geodesic Flows, Finite-Volume Cusps, Compact Reeb Flows, and the Sharp Logarithmic Scar Curve

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

The companion paper [Full Ruelle entropy and prevalent quantum unique ergodicity in negative curvature](https://doi.org/10.5281/zenodo.25721601) concerns closed manifolds of strictly negative curvature. The present paper develops the estimates it needs independently.

## Theorem 1

For normalized Laplace states let $H=-h^2\Delta_g$, $\ell=\log(1/h)$ and $c=\limsup_{h\to0}(\ell/h)\|(H-1)u_h\|_2$. Entropy and Lyapunov exponents use the unit-speed flow and natural logarithms. A width allowance bounds this residual from above. It imposes no hard cutoff on spectral support.

| Setting | Conclusion and scope | Proof |
| --- | --- | --- |
| Closed Anosov geodesic flows | For prevalent smooth metrics, every limit at $c=0$ is Liouville probability and attains full Ruelle entropy. Zero and positive curvature regions are allowed. | Sections 2–6 |
| Finite-volume cusps | Under pinched negative curvature and uniformly bounded curvature derivatives, every vague limit at $c=0$ is $\alpha m_L$ on the prevalent set. Each retained mass in $[0,1]$ occurs for quasimodes. Tightness gives equidistribution. Perturbations can keep the ends fixed. | Sections 4–5 and 9 |
| Compact Anosov Reeb flows | For each fixed smooth family of scalar microlocally unitary quantizations in Section 10.1, prevalence in the contact multiplier gives normalized contact volume. The generator residual is $o(h/\ell)$. | Section 10 |
| Logarithmic scars | The exact maximal mass on an oriented periodic orbit of a prevalent closed Anosov surface is $F(c/(2\chi))$, where $\chi$ is its positive exponent. The same formula holds for equal positive orbit exponents in higher dimension. | Sections 6–8 |

In each setting a single Borel exception is removed before choosing sequences or orbits. The statement leaves open the unrestricted problem for a prescribed metric. The cusp examples concern quasimodes and do not establish escape of exact eigenfunctions.

## Reading the curve

Write $n=d-1$, let $D_\nu$ be the integrated unstable log determinant at time one and put $D_*=\max_\nu D_\nu$ over invariant probabilities. For the closed metrics of Theorem 1,

$$
0\le D_\mu-h_\mu\le D_* F\!\left(\frac{nc}{2D_*}\right)\le\frac{nc}{2},
\qquad
\mu(\gamma)\le F\!\left(\frac{nc}{2D_\gamma}\right).
$$

The absolute deficit bound is sharp on surfaces. Equation (19) evaluates $F(b)$ by maximizing the mass in a unit interval for norm-one functions on the line with derivative norm at most $b$. Its value at zero is the continuous extension. Full localization begins at $2\pi\chi$ for equal exponents. When exponents differ, equation (20) gives two-sided bounds and the exact intermediate curve remains open.

## Reproduction

Use Tectonic and Python 3.8 or later. The program needs only the standard library. From this directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
python3 -I -B verify.py --surface 1
tectonic main.tex
~~~

The manifest covers all six other files. Check it before rebuilding because a new PDF can have a different creation timestamp.

The default run performs 51,099 checks in 37 groups. These cover finite Jacobi and cusp models, weighted sums, entropy chain rules, shift compression, the extremal profile and discrete Fourier averaging. The optional command evaluates the surface mass at $c/\chi=1$ and gives approximately $0.420959663437$. The checks do not establish long-time propagation, prevalence, entropy rigidity or sharpness. Those arguments are analytic.
