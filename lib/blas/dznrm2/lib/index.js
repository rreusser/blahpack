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
* Computes the Euclidean norm of a complex double-precision floating-point vector.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   When the sum of squares is safely in range (between 1e-140 and 1e140), the routine accumulates the squares of the real and imaginary parts in four partial sums instead of the reference's single left-to-right sum, and adds components below 2^-511 directly instead of to Blue's small-value accumulator. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Otherwise (any risk of overflow or underflow, or an Inf or NaN component) it uses the reference's scaled accumulation (Blue's algorithm), so scaling, overflow and underflow behavior and Inf and NaN results match the reference.
*
* @module @rreusser/blahpack/blas/dznrm2
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dznrm2 from './dznrm2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dznrm2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dznrm2 & { strided: typeof strided }} */ ( dznrm2 );
export { strided };
