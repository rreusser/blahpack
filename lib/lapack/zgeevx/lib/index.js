/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
* Computes eigenvalues, eigenvectors, and reciprocal condition numbers for a complex nonsymmetric matrix.
*
* @module @rreusser/blahpack/lapack/zgeevx
*
* @example
* import zgeevx from '@rreusser/blahpack/lapack/zgeevx';
* // See examples/index.js
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zgeevx from './zgeevx.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgeevx, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgeevx & { strided: typeof strided }} */ ( zgeevx );
export { strided };
