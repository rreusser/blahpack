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
* Performs one of the Hermitian rank k operations C := α·A·Aᴴ + β·C, or C := α·Aᴴ·A + β·C.
*
* @module @rreusser/blahpack/blas/zherk
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zherk from './zherk.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zherk, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zherk & { strided: typeof strided }} */ ( zherk );
export { strided };
