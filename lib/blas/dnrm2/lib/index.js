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
* Computes the Euclidean norm of a real double-precision vector.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   When the sum of squares is safely in range (between 1e-140 and 1e140), the routine accumulates the squares in four partial sums instead of the reference's single left-to-right sum, and adds entries below 2^-511 directly instead of to Blue's small-value accumulator. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Otherwise (any risk of overflow or underflow, or an Inf or NaN entry) it runs the reference's scaled loop (Blue's algorithm) unchanged, so scaling, overflow and underflow behavior and Inf and NaN results match the reference bit for bit.
*
* @module @rreusser/blahpack/blas/dnrm2
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dnrm2 from './dnrm2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dnrm2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dnrm2 & { strided: typeof strided }} */ ( dnrm2 );
export { strided };
