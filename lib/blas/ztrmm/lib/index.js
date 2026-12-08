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
* Performs one of the matrix-matrix operations B := α·op(A)·B, or B := α·B·op(A).
*
* @module @rreusser/blahpack/blas/ztrmm
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import ztrmm from './ztrmm.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ztrmm, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ztrmm & { strided: typeof strided }} */ ( ztrmm );
export { strided };
