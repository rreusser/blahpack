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
* -   Results match reference BLAS bit for bit: the tiled kernel sums each entry in the reference's order and applies `alpha` where the reference does.
* -   Signed zeros, Inf and NaN propagate as in the reference, including through its skips of updates whose multiplier is zero: a zero result is recomputed with those skips, and a call where an Inf, NaN or non-finite `alpha` could meet a skipped zero follows the reference's loops.
*
* @module @rreusser/blahpack/blas/dtrmm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dtrmm from './dtrmm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dtrmm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dtrmm & { strided: typeof strided }} */ ( dtrmm );
export { strided };
