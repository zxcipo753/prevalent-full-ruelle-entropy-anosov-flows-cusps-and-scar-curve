# Prevalent Full Ruelle Entropy for General Anosov Geodesic Flows, Finite-Volume Cusps, Compact Reeb Flows, and the Sharp Logarithmic Scar Curve

Qian Peng and Peiwei Wu · December 28, 2026

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised source](main.tex) · [Source archive](source.tar.gz) · [Verification program](verify.py) · [Citation metadata](CITATION.cff) · [First-release PDF](main.pdf)

## Editions

The first release is dated December 28, 2026. The PDF here is that release. The revised source adds componentwise entropy bounds, stability and spectral rigidity at equality, a prescribed-component theorem and a direct construction of every retained fraction at fixed cusp metrics. It also specifies the quantization hypotheses in Section 10.1. These revisions and the additional finite checks are absent from the first-release PDF and program. No new release identifier has been assigned.

## Theorem 1

For normalized Laplace states let $H=-h^2\Delta_g$, $\ell=\log(1/h)$ and $c=\limsup_{h\to0}(\ell/h)\|(H-1)u_h\|_2$. Entropy and Lyapunov exponents use the unit-speed flow and natural logarithms. A width allowance bounds this residual from above. Spectral tails are allowed.

| Setting | Conclusion and scope | Proof |
| --- | --- | --- |
| Closed Anosov geodesic flows | For prevalent smooth metrics every limit at $c=0$ is Liouville probability and attains full Ruelle entropy. No curvature sign is required. | Sections 2–6 |
| Finite-volume cusps | In the pinched class of Section 1.1 with bounded curvature derivatives of all orders, every vague limit at $c=0$ is $\alpha m_L$ on the prevalent set. Tightness gives equidistribution. One can fix the ends. Each fraction occurs for quasimodes at every admissible metric with a cusp. | Sections 4–5 and 9 |
| Compact Anosov Reeb flows | For each fixed smooth scalar quantization family satisfying Section 10.1, prevalence in the multiplier or separately its reciprocal gives normalized contact volume for the localized states there. The generator residual is $o(h/\ell)$. | Section 10 |
| Logarithmic scars | On a prevalent closed Anosov surface the exact maximal mass on an oriented periodic orbit is $F(c/(2\chi))$, with $\chi$ its positive exponent. The same formula holds for equal positive orbit exponents in higher dimension. The rest of a maximizing measure is Liouville. | Sections 6–8 |

The Borel exception is removed before choosing sequences or orbits. The Reeb exception may depend on the quantization family. The cusp examples concern quasimodes and do not establish escape of exact eigenfunctions.

## Reading the curve

Let $n=d-1$, write $D_\nu$ for the integrated unstable log determinant at time one and take $D_*=\max_\nu D_\nu$ over invariant probabilities. For the prevalent closed metrics of Theorem 1,

$$
0\le D_\mu-h_\mu\le D_* F\!\left(\frac{nc}{2D_*}\right)\le\frac{nc}{2},
\qquad
\mu(\gamma)\le F\!\left(\frac{nc}{2D_\gamma}\right).
$$

Equation (19) evaluates $F(b)$ by maximizing the mass in a unit interval for norm-one functions on the line with derivative norm at most $b$. Its value at zero is the continuous extension. Full localization begins at $2\pi\chi$ for equal exponents. At interior equality the rescaled spectral measure is fixed by the extremal profile. Section 8.3 bounds the mass for unequal exponents.

Theorem 12 describes the maximizers of the absolute deficit on surfaces. It constructs mixtures with an invariant probability whose periodic approximants have largest exponent tending to $D_\nu/n$. This holds for every invariant probability on a surface. A separate lower bound for prescribed components at every closed Anosov metric uses the integrated largest exponent $\bar\Lambda_\nu$. In particular, maximizing a Poisson integral gives a lower bound $q(c/(2\bar\Lambda_\nu))$ with $q(b)=b/2+O(b^2)$ near zero. The measure itself is attainable by $c=2\pi\bar\Lambda_\nu$ even at exceptional metrics.

## Companion results

The [first release of the negative-curvature paper](https://doi.org/10.5281/zenodo.25721601) is the reference for the historical constants in Section 7. Its [subsequent revision](https://github.com/zxcipo753/prevalent-full-ruelle-entropy-negative-curvature/blob/v1.0.1/main.tex#L1523-L1557) treats spectral laws and a linear residual bound in strict negative curvature, with a separate [small hard-window expansion](https://github.com/zxcipo753/prevalent-full-ruelle-entropy-negative-curvature/blob/v1.0.1/main.tex#L1885-L1930). The sharp curve here concerns a norm residual at every allowance. It does not give the sharp curve for hard spectral cutoffs.

The [finite-volume companion](https://github.com/zxcipo753/prevalent-full-ruelle-entropy-finite-volume-cusped-manifolds/releases/tag/v1.0.0) already proves prevalent full entropy of normalized surviving mass with compactly supported perturbations under broader end hypotheses. Section 9 addresses the separate realization question. The present proofs do not invoke the companion theorems.

## Reproduction

With Python 3.8 or later, from this directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
OMP_NUM_THREADS=1 python3 -I -B verify.py --surface 1
~~~

The standard-library program runs 51,663 finite checks in 51 groups. These include Jacobi and cusp models, entropy chain rules, translation compression, the profile Fourier identity, supporting-line intersections, Poisson filtering and discrete Fourier averaging. The optional command gives approximately $0.420959663437$. The mathematical results rely on analytic proofs. Finite tests cannot establish propagation estimates, prevalence, rigidity or sharpness.

The outer manifest includes the historical PDF. The archive contains the revised TeX source, the accompanying program, citation metadata and an internal checksum manifest. To typeset this edition, extract the archive into an empty directory and run `tectonic main.tex` there. No revised PDF is bundled.
