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
* Performs one of the Hermitian rank 2k operations C := α·A·Bᴴ + conj(α)·B·Aᴴ + β·C, or C := α·Aᴴ·B + conj(α)·Bᴴ·A + β·C.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   With `trans = 'no-transpose'`, each update of C adds the real products of both rank-1 terms as one expression, where the reference adds each complex product to C in turn. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   With `trans = 'conjugate-transpose'`, the tiled kernel sums both terms into one accumulator with `alpha` and `conj(alpha)` applied per term, then adds `beta*C`; the reference sums the two terms separately and applies `alpha` and `conj(alpha)` at the end.
* -   The reference's skip of the update when `A(j,l)` and `B(j,l)` are both zero (no-transpose) is kept, so Inf and NaN results there match the reference.
*
* @module @rreusser/blahpack/blas/zher2k
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zher2k from './zher2k.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zher2k, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zher2k & { strided: typeof strided }} */ ( zher2k );
export { strided };
