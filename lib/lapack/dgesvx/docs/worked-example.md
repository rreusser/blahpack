`dgesvx` is the expert driver for a general system $AX = B$: it solves it like [`dgesv`](../dgesv), optionally equilibrating $A$ first, and also returns the reciprocal condition number `rcond` and, for each right-hand side, a forward error bound `FERR` and a componentwise backward error `BERR` from iterative refinement.

Take the ill-conditioned $3 \times 3$ Hilbert matrix $H_{ij} = 1/(i + j + 1)$, whose condition number is $\kappa_1(H) = 748$ (see [`dgecon`](../dgecon)), with $b = H \, [1, 1, 1]^\mathsf{T}$, the row sums $\tfrac{11}{6}, \tfrac{13}{12}, \tfrac{47}{60}$. `dgesvx` has no ndarray form, so this calls the layout API with column-major `Float64Array`s (the outputs `equed` and `rcond` are one-element containers, and `null` workspace is allocated internally):

```js
import dgesvx from '@rreusser/blahpack/lapack/dgesvx';

const A = new Float64Array( [ 1, 1 / 2, 1 / 3, 1 / 2, 1 / 3, 1 / 4, 1 / 3, 1 / 4, 1 / 5 ] );
const B = new Float64Array( [ 11 / 6, 13 / 12, 47 / 60 ] );
const AF = new Float64Array( 9 );
const IPIV = new Int32Array( 3 );
const equed = [ 'none' ];
const R = new Float64Array( 3 );
const C = new Float64Array( 3 );
const X = new Float64Array( 3 );
const rcond = new Float64Array( 1 );
const FERR = new Float64Array( 1 );
const BERR = new Float64Array( 1 );

const info = dgesvx(
	'column-major', 'not-factored', 'no-transpose', 3, 1, A, 3, AF, 3, IPIV, 1,
	equed, R, 1, C, 1, B, 3, X, 3, rcond, FERR, 1, BERR, 1, null, null
);
// info => 0

const x = Array.from( X );
// x => [ ~1.0000000000000, ~1.0000000000000, ~1.0000000000000 ]

const r = rcond[ 0 ];
// r => ~0.0013369

const err = Math.max( ...x.map( ( v ) => Math.abs( v - 1 ) ) );
const bounded = ( err <= FERR[ 0 ] && FERR[ 0 ] < 1e-12 );
// bounded => true

const backwardStable = ( BERR[ 0 ] < Number.EPSILON );
// backwardStable => true
```

`X` is accurate to about 14 digits, slightly better than the 13 that $\log_{10} 748 \approx 2.9$ suggests, and `FERR` bounds the actual relative error $\lVert \hat x - x \rVert_\infty / \lVert \hat x \rVert_\infty$; `BERR` below machine precision says $\hat x$ solves a system within rounding of the given one. `AF` and `IPIV` receive the LU factors of $A$, which can be passed back with `fact = 'factored'` to solve for new right-hand sides; `fact = 'equilibrate'` scales a badly scaled $A$ first, reporting the scaling in `equed`, `R` and `C`. If `rcond` is below machine precision, `info` is $N + 1$: the solution is returned but should not be trusted.
