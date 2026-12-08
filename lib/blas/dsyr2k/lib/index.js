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
* -   With `trans = 'no-transpose'`, the tiled kernel forms each element of C from two dot products, each from zero and scaled by `alpha` once, added to C one after the other, where the reference adds both terms for each `l` into C in turn. A nonzero result can therefore differ from reference BLAS in the last bits; it agrees to within rounding error (the same backward-error bound). A zero result matches the reference exactly, its sign included: the routine forms it again in the reference's order. The order is kept for speed: the reference's order measured 8-11% slower at `n = 256`, 11% slower at `n = 512` (row-major) and 11-19% slower at `n = 1024` (ticket 0133).
* -   With `trans = 'no-transpose'`, Inf and NaN results match the reference: the reference skips the update when both `A(j,l)` and `B(j,l)` are zero, and when an Inf, NaN or non-finite `alpha` could make that skip matter, the routine follows the reference's order with its skips.
* -   With `trans = 'transpose'`, results match reference BLAS bit for bit, signed zeros included.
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
