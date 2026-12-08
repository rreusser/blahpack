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
* Performs one of the matrix-matrix operations C := α·op(A)·op(B) + β·C.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   With `transa = 'no-transpose'`, the blocked kernel adds the products in a different order from the reference: each element of C is formed as one complex dot product, scaled by `alpha` once and added to `beta*C` at the end, where the reference adds each term into C in turn. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   With `transa` equal to `'transpose'` or `'conjugate-transpose'`, the sum over K is the reference's, but `alpha*sum + beta*C` adds its four real products left to right instead of as two complex products, so the last bits can differ when `beta` is nonzero; with `beta = 0` the results are bit-identical.
* -   Whenever `alpha = 0`, results are bit-identical to the reference.
*
* @module @rreusser/blahpack/blas/zgemm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zgemm from './zgemm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgemm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgemm & { strided: typeof strided }} */ ( zgemm );
export { strided };
