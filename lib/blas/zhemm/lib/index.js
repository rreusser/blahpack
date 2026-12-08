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
* Performs one of the matrix-matrix operations C := α·A·B + β·C, or C := α·B·A + β·C.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   The kernel packs the Hermitian matrix into full rows and forms each element of C as one complex dot product over the whole reduction index (the real diagonal entering as a complex product), scaled by `alpha` once and added to `beta*C` at the end, adding the four real products left to right. The reference splits the sum into a part accumulated into C term by term and a part added at the end, and multiplies the diagonal separately. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Whenever `alpha = 0`, results are bit-identical to the reference, as are the quick returns.
*
* @module @rreusser/blahpack/blas/zhemm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zhemm from './zhemm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zhemm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zhemm & { strided: typeof strided }} */ ( zhemm );
export { strided };
