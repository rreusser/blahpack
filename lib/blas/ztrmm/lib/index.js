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
* Performs one of the matrix-matrix operations B := α·op(A)·B, or B := α·B·op(A).
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The tiled kernel sums each element's terms from zero, adds the triangular corner as a chain of real products and applies `alpha` once at the end; the reference starts from the diagonal term, adds one complex product at a time, applies `alpha` per term except for `side = 'left'` with a transpose, and sums downward where the effective triangle is lower. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Inf and NaN results match the reference: the reference skips updates whose multiplier is zero (and a scaling by one), and when an Inf, NaN or non-finite `alpha` could make that skip matter, the routine follows the reference's order with its skips. With finite data only the sign of a zero result can differ.
* -   Whenever `alpha = 0`, results are bit-identical to the reference, as are the quick returns.
*
* @module @rreusser/blahpack/blas/ztrmm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import ztrmm from './ztrmm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ztrmm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ztrmm & { strided: typeof strided }} */ ( ztrmm );
export { strided };
