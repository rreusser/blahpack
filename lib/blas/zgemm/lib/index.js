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
* Performs one of the matrix-matrix operations C := α·op(A)·op(B) + β·C.
*
* @module @rreusser/blahpack/blas/zgemm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zgemm from './zgemm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgemm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgemm & { strided: typeof strided }} */ ( zgemm );
export { strided };
