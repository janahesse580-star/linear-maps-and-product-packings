# Random linear maps, oblique product packings and energy directions

**janahesse580 · v1.0.0 · 2026-12-27 · Research preprint collection · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/linear-maps-and-product-packings/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25696553](https://doi.org/10.5281/zenodo.25696553)

The first paper optimizes a worst-direction comparison over arbitrary linear maps of absolute determinant one. The second starts with actual energy-minimizing sequences, gives a comparison in the reverse direction using dilations, and examines local minima under changes of period. The third permits a change of volume and compensates for short displacements by deleting labels. Its determinant bounds under radial tests and its bounds for actual configurations have separate hypotheses. The three papers specify all normalizations independently.

* [Sharp random volume-preserving comparisons for two Euclidean blocks](paper/transforms.pdf)
* [Block directions in hypersingular energy and periodic local minima](paper/directions.pdf)
* [Oblique products, random shears and collision counts in sphere packing](paper/tilts.pdf)

## Papers

### Sharp random volume-preserving comparisons for two Euclidean blocks

**[Read the paper](paper/transforms.pdf)** (17 pages) · [LaTeX](paper/transforms.tex) · [Literature comparison](docs/transforms-comparison.md)

#### Results

Use $x=(X,Y)$ in two Euclidean blocks of dimension $n$, put $s=2np$ with $p>1$, and let $d_m(x)^2=2((|X|^{2m}+|Y|^{2m})/2)^{1/m}$. At infinity take twice the larger squared length. Choose **one probability** on real linear maps with $|\det T|=1$. The quantity to minimize is

$$
\sup_{x\ne0}d_m(x)^s\mathbb{E}|Tx|^{-s}.
$$

* **Theorems 1.1 and 3.1** give exact solutions for every positive integer $m$, for $m=\infty$ and for a class of lengths defined by logarithmic averages. The constructed random map equalizes every direction.
* **Theorem 1.2** gives the optimum log cost divided by $s$ up to $O_{p,m}(\log n/n)$ for every fixed real $m\ge1$ and fixed $p>1$. The lower bound includes laws with no common bound on their condition numbers. **Proposition 1.3** gives a strict example where testing only the absolute difference of squares loses an exponential factor.
* **Propositions 6.1, 7.2 and 7.3** supply the determinant increment, the moment bound uniform in the spectrum and the comparison for positive parts of signed quadratic forms. **Corollary 10.1** transfers the kernel bound to periodic energies. The sharpness result concerns the worst direction. It does not assert that near-minimizing point configurations realize that cost.

#### Checks

[check_transforms.py](code/check_transforms.py) verifies a derivative sign and 12 series identities symbolically, checks 2,036 tableaux and compares five sphere integral ratios and 32 spectral products numerically. [check_gaussian.py](code/check_gaussian.py) encloses 48 moment ratios by rational arithmetic. [check_gap.py](code/check_gap.py) checks the strict example using integers and fractions. The tests have no role in the proof of uniformity.

### Block directions in hypersingular energy and periodic local minima

**[Read the paper](paper/directions.pdf)** (17 pages) · [LaTeX](paper/directions.tex) · [Literature comparison](docs/directions-comparison.md)

#### Results

For a periodic set of fixed intensity, sample directed displacements with probability proportional to $d_t^{-s}$, where $s>N$ in dimension $N$. Here $d_t$ is the dimension-weighted power mean of order $2/t$ of the normalized block lengths. At $t=0$ use their maximum.

* **Theorem 1.1** gives a relative entropy lower bound using Dirichlet parameters $st w_i/2$ for each limiting law along minimizing sequences at fixed $t>0$. Equality identifies each marginal. **Theorem 1.2 and Proposition 3.1** give an upper bound for two Euclidean blocks at $0<t\le1$, including different dimensions. Integrating compares the infimal energies.
* **Theorem 4.1 and Corollary 4.2** describe a positive dilation mixture with independent increments and a nested version. Formula (4.2) expresses the exact excess over a gamma-function comparison through the average energy of one common configuration, optimized after averaging.
* **Theorem 5.1** computes the sharp directional constant for block diagonal maps of absolute determinant one with a fixed outer tree of power means and maxima. This comparison goes in the opposite direction to the unrestricted map problem in the companion paper.
* **Theorem 6.1** constructs strict local minima in two sufficiently large blocks with outer exponent $q>2$ under perturbations of each finite period above a common inverse-power threshold. The neighborhood may depend on the period. The hard endpoint is proved separately in §9. For equal blocks the relative entropy tends to its maximum as first the inverse power and then the dimensions go to infinity. The gap in log separation from the global optimum grows as half the log dimension up to a bounded term.

#### Checks

[check_directions.py](code/check_directions.py) verifies the two cancellations symbolically, differentiates three rectangular examples averaged over all sign matrices, and tests nine subtracted entropy integrals and three log-gamma exponents. [check_parity.py](code/check_parity.py) uses exact arithmetic for shortest labels and ranks of 18,694 nontrivial phase lifts in dimensions 4 and 3 with $q=4$. Lifts can represent the same character. [check_volume.py](code/check_volume.py) tests the derivative of the log covolume formula at 171 inputs. These are finite checks. The uniform conclusions use the analytic arguments.

### Oblique products, random shears and collision counts in sphere packing

**[Read the paper](paper/tilts.pdf)** (31 pages) · [LaTeX](paper/tilts.tex) · [Literature comparison](docs/tilts-comparison.md)

#### Results

All separations are one. In dimension $n$, $\rho_n$ denotes the supremal center intensity, $V_n$ the unit ball volume, and $g_n=V_n\rho_n=2^n\Delta_n$. A conflict is an ordered displacement of length strictly less than one.

* **Theorem 1.1** gives a linear image of any product of two unit-separated periodic inputs in dimensions $n\ge m$ retaining all but an $\exp(-0.0004n)$ fraction of the labels for large $n$. Its determinant is $(5/8)^{m/2}$. This version uses the spherical kernel in Zubrilina's preprint. A classical spherical code bound gives $(157/250)^{m/2}$. **Proposition 2.1** gives the benchmark for a universal map without deletion.
* **Theorem 3.1** bounds arbitrarily translated cross counts by critical inverse powers restricted to an open ball on the two self sides. **Theorems 4.1 and 5.1** give comparisons for hard packings and hypersingular energies, allowing varying parameters in the stated ranges.
* **Theorem 6.1 and Lemma 6.2** compare a truncated ellipsoid volume to a determinant problem and simultaneously control two Gaussian quadratic tests. The lower volume estimate has slack in the radius. **Theorem 7.1** computes the asymptotically optimal determinant under every support volume constraint. This limits what follows from uniform radial tests. Actual packings need not realize those test measures.
* **Theorems 10.1, 11.1 and 12.1** combine a convolution of unequal spherical steps and a signed mixture for a projected ball to bound the mean collision count of a strong tilt from below by $1-o(1)$ times the intensity benchmark. The two packing inputs have different explicit density hypotheses. **Theorem 13.1** gives a different bound for all nonnegative weights on joint inputs with maximum-block separation, before observing the orientation.
* **Theorems 14.1, 15.1 and 16.1** give an iterated row variance for fixed marks and the best limiting retention on exact repeated products under a special family of shears. For fixed $n,k$, as the common period grows, the latter tends to $\min(k^{kn/2}V_{kn}\rho_n^k,g_{kn})$ under the stated independence and intensity assumptions. Attainment uses a good trial in the output dimension. The comparison with randomly sampled shears is an unbounded gap in specified guarantees.

#### Checks

[check_constants.py](code/check_constants.py) certifies decimal margins and thresholds with fractions. [verify.py](code/verify.py) checks the radial envelope on 20,000 samples and compares 120 rational block matrices. [check_caps.py](code/check_caps.py) integrates 15 pairs of caps and tests the cubic correction on 2,400 angles. [joint.py](code/joint.py) checks spectral margins, 100 angular tests and an averaging example. [verify_shear.py](code/verify_shear.py) enumerates 188 slopes in small grids and makes 1,080 basis and phase checks. [check_rows.py](code/check_rows.py) independently integrates step functions for two rows, checks 56 exact matrices and enumerates 1,057 mixed-radix points. The row estimates use a theoretical truncation bound and floating-point arithmetic. Neither finite sampling nor numerical quadrature proves the asymptotic statements.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Random linear maps, oblique product packings and energy directions*. Version 1.0.0. Zenodo. [10.5281/zenodo.25696553](https://doi.org/10.5281/zenodo.25696553). For a specific paper, give its title and page or theorem number as well.
