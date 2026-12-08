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
* -   With `transa = 'no-transpose'`, the blocked kernel adds the products in a different order from the reference: each element of C is formed as one dot product, scaled by `alpha` once and then added to `beta*C`, where the reference adds each term `alpha*B(l,j)*A(i,l)` into C in turn. With `transa = 'transpose'` and `K > 256`, the sum is split into panels of 256 and each panel is added to C separately. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   With `transa = 'transpose'` and `K <= 256`, and whenever `alpha = 0`, results are bit-identical to the reference, as are the quick returns.
*
* @module @rreusser/blahpack/blas/dgemm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dgemm from './dgemm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dgemm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dgemm & { strided: typeof strided }} */ ( dgemm );
export { strided };
