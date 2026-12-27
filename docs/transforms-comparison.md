# One law on volume-preserving maps for two Euclidean blocks

Literature checked on 27 December 2026. The decisive restrictions here are a single law on invertible linear maps, determinant of modulus one for every realization, inverse power strictly larger than dimension and a supremum over all individual directions. The lower test must be chosen before seeing a realization.

## Negative powers and probability transforms

* [Koldobsky, Theorem 1](https://doi.org/10.4153/CMB-1999-040-5) ([preprint](https://arxiv.org/abs/math/9610208)) treats embeddings through positive definite distributions in the locally integrable negative power range. [Kalton and Koldobsky, Lemma 3.2 and Theorems 1.2 and 4.4](https://doi.org/10.1016/j.aim.2004.09.002) relate negative moments and intersection bodies to subspaces of function spaces. In particular their Lemma 3.2 requires an exponent strictly above minus the dimension. Our exponent for the kernel is strictly below minus the dimension, and the theorem compares ordinary functions away from the origin.
* [Kalton and Zymonopoulou, §§4–6](https://doi.org/10.1016/j.aim.2011.02.019) ([text](https://kaltonmemorial.missouri.edu/assets/docs/adv2011b.pdf)) use Mellin transforms of absolute norms. Their Theorem 6.6 builds embeddings of direct sums with an outer parameter between one and two. The admissible maps, kernel powers and optimization objective in Theorems 1.1–1.2 here differ.
* [Lijoi and Regazzini, Theorem 1 and (3.1)](https://doi.org/10.1214/009117904000000270) ([text](https://arxiv.org/abs/math/0410151)) contain the transform underlying (3.3) of our paper. The Dirichlet identity is classical. Theorem 3.1 couples the mean to a beta variable, changes measure to undo a determinant factor and uses preservation of the difference of squares for exact optimality. Remark 3.2 concerns only scalar hyperbolic rotations with independent Haar factor.

## Matrix theory and the precise overlap

For background compare [Thompson and Therianos, Theorem 1](https://doi.org/10.1017/S0004972700044324), [Thompson and Therianos, positive definite product inequalities, Theorem 1](https://doi.org/10.4153/CJM-1972-061-6), and [Li and Poon, Lemma 2.1, equations (1)–(3)](https://doi.org/10.1080/0308108031000069164) ([author PDF](https://faculty.sites.iastate.edu/ytpoon/files/inline-files/26.pdf)). The required additive paired majorization is a consequence of the Horn inequalities as recorded in the last source. The following derivation avoids identifying a restricted extreme-index inequality with the full statement.

Let $K=V^{\ast}V$ be positive semidefinite of size $2n$, with two column groups $V_1,V_2$ of size $n$. Write $\lambda,\alpha,\beta$ for decreasing spectra of $K$ and its two diagonal blocks. The eigenvalues of the summands $V_jV_j^{\ast}$ of $VV^{\ast}$ are the block spectra padded by $n$ zeros. Given $I=\lbrace i_1 < \cdots < i_k\rbrace \subset[1,n]$, use index sets

$$
J_0=I\cup(2n+1-I),\qquad J_1=J_2=[1,k]\cup[n+1,n+k].
$$

For $c=n-k$ the input partitions are both $(c^k)$ and the output partition has rows $c+\mu_i$ followed by $c-\mu_i$ in reverse order, $\mu_i=c-i_i+i$ where $i_i$ denotes the $i$th selected index. Remove one input rectangle. Fill top row $i$ of the skew diagram with $i$. In each lower column of height $r$ put the largest $r$ letters of $[1,k]$ in increasing order. The lower rows are weakly increasing and letter $i$ occurs $c-\mu_i$ times there. In any prefix of the reading word, a lower letter $i+1$ can be paired with the $i$ above it unless it starts a column. At most $\mu_i-\mu_{i+1}$ columns start this way, exactly the slack available from the top rows. This proves positivity of the Littlewood–Richardson coefficient. The Horn inequality gives

$$
\sum_{i\in I}(\lambda_i+\lambda_{2n+1-i})\le\sum_{i=1}^k(\alpha_i+\beta_i).
$$

The traces agree. A scalar shift extends this to Hermitian matrices. No separate priority is claimed for the paired statement. The determinant increment, uniform high moment argument and the choice of one common prior for axes and interior directions still require proofs.

## Uniformity of the moment estimate

[Butler and Paolella, Theorem 9](https://doi.org/10.3150/07-BEJ6169) ([text](https://arxiv.org/abs/0803.2132)) compute a limiting ratio for a tail approximation to a ratio of quadratic forms under specific endpoint and multiplicity hypotheses. Proposition 7.2 here is a two-sided inequality for every real order at least one and a single nonzero positive semidefinite quadratic form. The lower factor is an absolute constant divided by the square root of the order. This order is necessary already in rank one. In Proposition 7.3 the indefinite case is handled by inertia and averaging within eigenspaces.

Within the sources checked we did not find the exact finite-dimensional comparison, the unrestricted scalar limit in this normalization or the strict comparison in Proposition 1.3. No claim of priority is made for the integral transforms, the majorization or saddlepoint tilting. The pressure application is a one-sided bound. It does not assert sharpness for optimal periodic configurations.
