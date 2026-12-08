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
* Performs one of the symmetric rank 2k operations C := α·A·Bᵀ + α·B·Aᵀ + β·C, or C := α·Aᵀ·B + α·Bᵀ·A + β·C.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   With `trans = 'no-transpose'`, the tiled kernel forms each element of C from two dot products, each from zero and scaled by `alpha` once, added to C one after the other, where the reference adds both terms for each `l` into C in turn. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   With `trans = 'transpose'`, the sums are in the reference's order and the values match; with `beta = 0` a zero result can differ in sign.
* -   Inf and NaN results match the reference: the reference skips the update when both `A(j,l)` and `B(j,l)` are zero (no-transpose), and when an Inf, NaN or non-finite `alpha` could make that skip matter, the routine follows the reference's order with its skips. With finite data only the sign of a zero result can differ.
*
* @module @rreusser/blahpack/blas/dsyr2k
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dsyr2k from './dsyr2k.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsyr2k, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsyr2k & { strided: typeof strided }} */ ( dsyr2k );
export { strided };
