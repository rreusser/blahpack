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
* Performs one of the Hermitian rank k operations C := α·A·Aᴴ + β·C, or C := α·Aᴴ·A + β·C.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   With `trans = 'no-transpose'`, the tiled kernel forms each element of C as one complex dot product from zero, scaled by `alpha` once and added to `beta*C` at the end (on the diagonal, `alpha` times the sum of `re^2 + im^2`), where the reference adds each term into C in turn. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   With `trans = 'conjugate-transpose'`, results are bit-identical to the reference.
*
* @module @rreusser/blahpack/blas/zherk
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zherk from './zherk.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zherk, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zherk & { strided: typeof strided }} */ ( zherk );
export { strided };
