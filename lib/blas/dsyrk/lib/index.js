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
* Performs one of the symmetric rank k operations C := α·A·Aᵀ + β·C, or C := α·Aᵀ·A + β·C.
*
* ## Notes
*
* -   The reference's skip of the update for a zero `A(j,l)` (no-transpose) is kept, so an Inf or NaN in `A` (or a non-finite `alpha`) never reaches `C` through a skipped term, as in the reference; such cases match bit for bit, signed zeros included.
*
* @module @rreusser/blahpack/blas/dsyrk
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dsyrk from './dsyrk.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsyrk, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsyrk & { strided: typeof strided }} */ ( dsyrk );
export { strided };
