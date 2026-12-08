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
* -   The tiled kernel sums each update from zero in ascending order and subtracts it as one partial sum, where the reference subtracts one term at a time, in most branches from the far end toward the diagonal. With `side = 'right'` and a transpose it scales by `alpha` before the solve rather than after. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Inf and NaN results match the reference: the reference skips updates whose multiplier is zero (and a scaling by one), and when an Inf, NaN or non-finite `alpha` could make that skip matter, the routine follows the reference's order with its skips. With finite data only the sign of a zero result can differ.
* -   Whenever `alpha = 0`, results are bit-identical to the reference, as are the quick returns.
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
