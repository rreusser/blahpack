/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

'use strict';

/**
* Applies a complex elementary reflector `H = I - tau*v*v^H`, whose vector `v` has an implicit unit first element, to a complex M-by-N matrix C from the left or the right.
*
* ## Notes
*
* -   The first logical element of `v` (the one at `offsetV`) is taken to be one and is never read or written, so callers need not store 1 there: it may hold, for example, the diagonal of a QR factor.
* -   The argument list is that of `zlarf`, so a caller can switch between the two by name.
* -   `tau` is an element of a `Complex128Array` (`tau, offsetTau`), as in `zlarf`.
* -   A negative `strideV` addresses the same logical vector as the stdlib convention: logical element `k` is at `offsetV + k*strideV`. The reference's own `INCV < 0` handling reads outside V (see DIFFERENCES.md).
*
* @module @rreusser/blahpack/lapack/zlarf1f
*
* @example
* import Complex128Array from '@stdlib/array/complex128';
* import zlarf1f from '@rreusser/blahpack/lapack/zlarf1f';
*
* var v = new Complex128Array( [ 9.0, 9.0, 0.5, 0.5 ] ); // v(1) is not read
* var tau = new Complex128Array( [ 1.5, 0.3 ] );
* var C = new Complex128Array( [ 1.0, 0.0, 3.0, 1.0 ] );
* var WORK = new Complex128Array( 1 );
*
* zlarf1f( 'column-major', 'left', 2, 1, v, 1, tau, C, 2, WORK );
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zlarf1f from './zlarf1f.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zlarf1f, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zlarf1f & { strided: typeof strided }} */ ( zlarf1f );
export { strided };
