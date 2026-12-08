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
* Performs the matrix-vector operation y := α·A·x + β·y.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The blocked kernel processes four columns at a time and groups a few sums: it adds four column terms to y at once, and adds the diagonal term and `alpha` times the column sum to y together, where the reference adds one term at a time.
* -   For row-major `A`, the kernel runs the other triangle's algorithm on the transposed view, so which half of each row is added into y term by term and which half is summed first is swapped relative to the reference. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   The `beta` scaling and the quick returns match the reference.
*
* @module @rreusser/blahpack/blas/dsymv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dsymv from './dsymv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsymv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsymv & { strided: typeof strided }} */ ( dsymv );
export { strided };
