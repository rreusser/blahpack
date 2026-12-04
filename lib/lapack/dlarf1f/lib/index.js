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
* Apply a real elementary reflector, with an implicit unit first element of v, to a real M-by-N matrix.
*
* ## Notes
*
* -   The reflector is `H = I - tau*v*v**T` with `v(1)` equal to 1. That
*     element of `v` is never read or written, so the caller need not store a
*     1 there (with `dlarf` it must). The arguments are those of `dlarf`.
* -   Logical element `k` of `v` is at `offsetV + (k-1)*strideV` for either
*     sign of `strideV`; see `DIFFERENCES.md` for how this differs from the
*     reference when `INCV < 0`.
*
* @module @rreusser/blahpack/lapack/dlarf1f
*
* @example
* import dlarf1f from '@rreusser/blahpack/lapack/dlarf1f';
*
* var C = new Float64Array( [ 1.0, 2.0 ] );
* var v = new Float64Array( [ 0.0, 1.0 ] );
*
* dlarf1f( 'column-major', 'left', 2, 1, v, 1, 1.0, C, 2, null );
* // C => <Float64Array>[ -2.0, -1.0 ]
*/

'use strict';

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dlarf1f from './dlarf1f.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarf1f, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarf1f & { strided: typeof strided }} */ ( dlarf1f );
export { strided };
