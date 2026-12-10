`dposvx` is the expert driver for a symmetric positive definite system $AX = B$: it solves it with a Cholesky factorization like [`dposv`](../dposv), optionally equilibrating $A$ first, and also returns the reciprocal condition number `rcond`, a forward error bound `FERR` and a backward error `BERR` for each right-hand side.

Equilibration matters when the unknowns have very different scales. The matrix below is $A = D M D$ with $D = \mathrm{diag}(10^6, 2)$ and the well-conditioned $M = \begin{bmatrix} 1 & \tfrac12 \\ \tfrac12 & 1 \end{bmatrix}$, so $\kappa_1(A) \approx 3.3 \times 10^{11}$ while $\kappa_1(M) = 3$:

$$
A = \begin{bmatrix} 10^{12} & 10^6 \\ 10^6 & 4 \end{bmatrix}, \qquad b = A \begin{bmatrix} 1 \\ 2 \end{bmatrix}.
$$

With `fact = 'equilibrate'`, `dposvx` scales $A$ to $\mathrm{diag}(s) \, A \, \mathrm{diag}(s)$ with $s_i = 1/\sqrt{a_{ii}}$, which recovers $M$. It has no ndarray form, so this calls the layout API with column-major `Float64Array`s:

```js
import dposvx from '@rreusser/blahpack/lapack/dposvx';

const A = new Float64Array( [ 1e12, 1e6, 1e6, 4 ] );
const B = new Float64Array( [ 1e12 + 2e6, 1e6 + 8 ] );
const AF = new Float64Array( 4 );
const equed = [ 'none' ];
const S = new Float64Array( 2 );
const X = new Float64Array( 2 );
const rcond = new Float64Array( 1 );
const FERR = new Float64Array( 1 );
const BERR = new Float64Array( 1 );

const info = dposvx(
	'column-major', 'equilibrate', 'upper', 2, 1, A, 2, AF, 2,
	equed, S, 1, B, 2, X, 2, rcond, FERR, 1, BERR, 1, null, null
);
// info => 0

const [ scaled, s, x, r ] = [ equed[ 0 ], Array.from( S ), Array.from( X ), rcond[ 0 ] ];
// scaled => 'yes'
// s => [ 1e-6, 0.5 ]
// x => [ 1, 2 ]
// r => ~0.33333

const small = ( FERR[ 0 ] < 1e-9 && BERR[ 0 ] < Number.EPSILON );
// small => true
```

`equed` is `'yes'` and `rcond` is that of the scaled matrix $M$, $1/3$. On exit the upper triangle of `A` and `B` hold the scaled system and `AF` its Cholesky factor, while `X` solves the original one. Without scaling, `'not-factored'` reports `rcond` $\approx 3 \times 10^{-12}$ for the same system, although the scaled one shows it is easy to solve. For a general matrix, see [`dgesvx`](../dgesvx).
