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
* Performs one of the matrix-vector operations x := A·x, or x := Aᵀ·x.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The blocked kernel adds four terms together before adding them to x, where the reference adds one term at a time, and for the lower triangle it sums in ascending order where the reference sums in descending order. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   The reference's skip of a column when `x(j) = 0` (no transpose) is kept, so an Inf or NaN in a skipped column never reaches the result, as in the reference; such cases match bit for bit, signed zeros included.
*
* @module @rreusser/blahpack/blas/dtrmv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dtrmv from './dtrmv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dtrmv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dtrmv & { strided: typeof strided }} */ ( dtrmv );
export { strided };
