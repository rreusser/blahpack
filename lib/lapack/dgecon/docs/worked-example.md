`dgecon` estimates the reciprocal condition number $\mathrm{rcond} = 1 / (\lVert A \rVert \, \lVert A^{-1} \rVert)$ of a general square matrix $A$, in the 1-norm or the infinity norm, from the LU factors that [`dgetrf`](../dgetrf) computes.

**Example: the Hilbert matrix.** The Hilbert matrix $H_{ij} = 1/(i + j + 1)$ (0-based) is a classic ill-conditioned matrix. For $n = 3$,

$$
H = \begin{bmatrix} 1 & \tfrac{1}{2} & \tfrac{1}{3} \\ \tfrac{1}{2} & \tfrac{1}{3} & \tfrac{1}{4} \\ \tfrac{1}{3} & \tfrac{1}{4} & \tfrac{1}{5} \end{bmatrix},
\qquad
H^{-1} = \begin{bmatrix} 9 & -36 & 30 \\ -36 & 192 & -180 \\ 30 & -180 & 180 \end{bmatrix}.
$$

The 1-norm is the largest column sum of absolute values, so $\lVert H \rVert_1 = \tfrac{11}{6}$ and $\lVert H^{-1} \rVert_1 = 408$. The condition number is $\kappa_1(H) = \tfrac{11}{6} \cdot 408 = 748$.

`dgecon` needs the norm of the original matrix, so compute it with [`dlange`](../dlange) before `dgetrf` overwrites $H$. The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array).

```js
import array from '@stdlib/ndarray-array';
import dlange from '@rreusser/blahpack/lapack/dlange/ndarray';
import dgetrf from '@rreusser/blahpack/lapack/dgetrf/ndarray';
import dgecon from '@rreusser/blahpack/lapack/dgecon/ndarray';

const H = array( [
	[ 1, 1 / 2, 1 / 3 ],
	[ 1 / 2, 1 / 3, 1 / 4 ],
	[ 1 / 3, 1 / 4, 1 / 5 ]
] );

const anorm = dlange( 'one-norm', 3, H );
// anorm => ~1.83333

const { info } = dgetrf( H );
// info => 0

const { rcond } = dgecon( 'one-norm', H, anorm );
// rcond => ~0.0013369

const kappa = 1 / rcond;
// kappa => ~748.00
```

The result is an estimate, not an exact value. `dgecon` estimates $\lVert A^{-1} \rVert_1$ from below without forming $A^{-1}$, so `rcond` can come out larger than the truth, though rarely by much. For this matrix it matches $1/748$ to about 14 digits. For $n = 4$ it gives $\kappa_1 \approx 28375$, also the exact value.

As a rule of thumb, solving $Ax = b$ loses about $\log_{10} \kappa$ significant digits. Double precision carries about 16, so $\log_{10} 748 \approx 2.9$ leaves about 13 correct digits here. When `rcond` is near machine epsilon ($\approx 2.2 \times 10^{-16}$), treat $A$ as singular. A well-conditioned matrix such as the identity has `rcond` $= 1$.

Use `'inf-norm'` with an infinity-norm `anorm` to estimate $\kappa_\infty$ instead. To solve with the same factors, pass them to [`dgetrs`](../dgetrs). For a solve that also reports `rcond` and error bounds, use [`dgesvx`](../dgesvx).
