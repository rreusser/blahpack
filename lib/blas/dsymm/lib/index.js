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
