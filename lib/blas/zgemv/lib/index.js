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
* Performs one of the matrix-vector operations y := α·A·x + β·y, or y := α·Aᵀ·x + β·y, or y := α·Aᴴ·x + β·y.
*
* @module @rreusser/blahpack/blas/zgemv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zgemv from './zgemv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgemv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgemv & { strided: typeof strided }} */ ( zgemv );
export { strided };
