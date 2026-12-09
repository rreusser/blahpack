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
* Computes all the eigenvalues of the symmetric positive definite tridiagonal matrix associated with the qd array Z.
*
* ## Notes
*
* ### Known divergence from the reference implementation
*
* -   On the INFO = 2 exit (the dqds iteration limit reached), the routine adds the shift back and repacks the qd array. With several unfinished blocks, the reference repeats this restore pass over the same block, and if a negative split marker under that block stops its search for the previous block, it repeats the pass forever. Where the reference would repeat forever, this routine stops and returns INFO = 2 with the state after the passes the reference makes before it starts repeating. On every INFO = 2 exit where the reference returns, the results match it bit for bit (ticket 0059).
*
* @module @rreusser/blahpack/lapack/dlasq2
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dlasq2 from './dlasq2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlasq2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlasq2 & { strided: typeof strided }} */ ( dlasq2 );
export { strided };
