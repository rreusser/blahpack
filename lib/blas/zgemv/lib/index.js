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
* Performs one of the matrix-vector operations y := α·A·x + β·y, or y := α·Aᵀ·x + β·y, or y := α·Aᴴ·x + β·y.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The kernel chooses its loop by storage, not by `trans`. Column-major `A` (the smaller stride along a column) is bit-identical to the reference for every `trans`.
* -   Row-major `A` departs: without a transpose each element of y is a dot product scaled by `alpha` at the end, where the reference adds `alpha*x(j)*A(i,j)` into y term by term; with a transpose or conjugate transpose `alpha` is applied per term, where the reference sums first and applies `alpha` once. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   The `beta` scaling and the quick returns match the reference.
*
* @module @rreusser/blahpack/blas/zgemv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zgemv from './zgemv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgemv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgemv & { strided: typeof strided }} */ ( zgemv );
export { strided };
