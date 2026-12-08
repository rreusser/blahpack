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
* -   Results match reference BLAS bit for bit, signed zeros included, on every branch but two: with `side = 'left'`, `uplo = 'lower'` and `transa = 'transpose'`, and with `side = 'right'`, `uplo = 'lower'` and `transa = 'no-transpose'`, the reference sums each update outward from the diagonal, one term at a time, so no row can start before the one next to it is solved. The kernel keeps its 4x4 tile there, summing each update from zero and subtracting it as one partial sum; results can differ from reference BLAS in the last bits, within the same backward-error bound, but a result that comes out zero is solved again in the reference's order, so its sign is the reference's. Matching costs about 1.45-1.55x at n = 128 to 512 (a one-row kernel), so the tile is kept (ticket 0133).
* -   Inf and NaN results match the reference on every branch: the reference skips updates whose multiplier is zero, and when an Inf, NaN or non-finite `alpha` could make that skip matter, the routine follows the reference's order with its skips.
*
* @module @rreusser/blahpack/blas/dtrsm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dtrsm from './dtrsm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dtrsm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dtrsm & { strided: typeof strided }} */ ( dtrsm );
export { strided };
