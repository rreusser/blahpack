/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
* Performs one of the matrix-vector operations y := α·A·x + β·y, or y := α·Aᵀ·x + β·y.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The kernel chooses its loop by storage, not by `trans`, and blocks four rows or columns at a time. Column-major `A` (the smaller stride along a column) with `trans = 'transpose'` is bit-identical to the reference.
* -   Column-major without a transpose adds the products of four columns together before adding them to y, where the reference adds them one at a time. Row-major without a transpose forms each element of y as a dot product scaled by `alpha` at the end, where the reference adds `alpha*x(j)*A(i,j)` into y term by term; row-major with a transpose does the opposite. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   The `beta` scaling and the quick returns match the reference.
*
* @module @rreusser/blahpack/blas/dgemv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dgemv from './dgemv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dgemv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dgemv & { strided: typeof strided }} */ ( dgemv );
export { strided };
