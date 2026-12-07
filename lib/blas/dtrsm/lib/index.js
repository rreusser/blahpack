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
* Solves one of the matrix equations op(A)·X = α·B, or X·op(A) = α·B.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   With finite `A`, `B` and `alpha` and a nonsingular `A`, results match the reference BLAS to rounding; the blocked kernels add in a different order.
* -   The reference skips an update whenever the entry it would multiply by is zero (`IF (B(K,J).NE.ZERO)` on the left without a transpose, `IF (A(K,J).NE.ZERO)` or `IF (A(J,K).NE.ZERO)` on the right), so it never forms `0*Inf`. The blocked kernels here always do the update, so an Inf or NaN in `A`, `B` or `alpha` can give NaN entries where the reference returns a finite value: for example, where an Inf in `A` meets a zero in `B`, `Inf*0` turns an entry the reference computes as finite into NaN. An infinite `alpha` can also give Inf where the reference gives NaN.
* -   A zero on a non-unit diagonal of `A` (a singular `A`) behaves the same way: where the reference skips the division because the entry of `B` is zero, this routine divides `0/0` and returns NaN.
* -   This is a deliberate trade: honoring every skip slowed order-8 problems by 7–35%. Check `A`, `B` and `alpha` for non-finite values first if you need the reference's results for them.
*
* @module @rreusser/blahpack/blas/dtrsm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dtrsm from './dtrsm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dtrsm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dtrsm & { strided: typeof strided }} */ ( dtrsm );
export { strided };
