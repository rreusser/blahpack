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
* Performs the matrix-vector operation y := α·A·x + β·y.
*
* @module @rreusser/blahpack/blas/zhemv
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zhemv from './zhemv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zhemv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zhemv & { strided: typeof strided }} */ ( zhemv );
export { strided };
