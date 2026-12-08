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
* Performs one of the Hermitian rank 2k operations C := α·A·Bᴴ + conj(α)·B·Aᴴ + β·C, or C := α·Aᴴ·B + conj(α)·Bᴴ·A + β·C.
*
* @module @rreusser/blahpack/blas/zher2k
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zher2k from './zher2k.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zher2k, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zher2k & { strided: typeof strided }} */ ( zher2k );
export { strided };
