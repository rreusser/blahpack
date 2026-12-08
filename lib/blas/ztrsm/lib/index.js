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
* Solves one of the matrix equations op(A)·X = α·B, or X·op(A) = α·B.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   Results match reference BLAS bit for bit, signed zeros included, on every branch but two: with `side = 'left'`, `uplo = 'lower'` and a transpose, and with `side = 'right'`, `uplo = 'lower'` and no transpose, the reference sums each update outward from the diagonal, one term at a time, so no row can start before the one next to it is solved. The kernel keeps its 2x2 tile there, summing each update from zero and subtracting it as one partial sum; nonzero results can differ from reference BLAS in the last bits, within the same backward-error bound. Zero results match it, signs included: a column block whose result has a zero part is solved again in the reference's order. Matching costs 3.4-7.6% at n = 512 (a one-row kernel; wider ones were slower), so the tile is kept (ticket 0133).
* -   Inf and NaN results match the reference on every branch: when an Inf, NaN or non-finite `alpha` could make its skips of a zero multiplier matter, the routine follows the reference's order with its skips.
*
* @module @rreusser/blahpack/blas/ztrsm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import ztrsm from './ztrsm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ztrsm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ztrsm & { strided: typeof strided }} */ ( ztrsm );
export { strided };
