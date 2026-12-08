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
* -   Except for small shapes, the kernel packs the symmetric matrix into full rows and forms each element of C as one dot product over the whole reduction index, scaled by `alpha` once and added to `beta*C` at the end. The reference splits the sum into a part accumulated into C term by term and a part added at the end, in an order that depends on `side` and `uplo`. Results can therefore differ from reference BLAS in the last bits; they agree to within rounding error (the same backward-error bound). The order is kept for speed (ticket 0133).
* -   Small shapes (`M < 4` or `N < 2` with `side = 'left'`, `N < 4` or `M < 2` with `side = 'right'`) run the reference loops and are bit-identical, as are `alpha = 0` and the quick returns.
*
* @module @rreusser/blahpack/blas/dsymm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dsymm from './dsymm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsymm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsymm & { strided: typeof strided }} */ ( dsymm );
export { strided };
