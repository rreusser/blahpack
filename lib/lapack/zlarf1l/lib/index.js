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
* Applies a complex elementary reflector `H = I - tau*v*v^H`, whose vector `v` has an implicit unit last element, to a complex M-by-N matrix C from the left or the right.
*
* ## Notes
*
* -   The last logical element of `v` (element M for `'left'`, N for `'right'`, at `offsetV + (M-1)*strideV` or `offsetV + (N-1)*strideV`) is taken to be one and is never read or written, so callers need not store 1 there: it may hold, for example, the diagonal of a QL factor.
* -   Leading zeros of `v` are skipped (the reference's FIRSTV scan); the trailing unit element is never trimmed.
* -   The argument list is that of `zlarf`, so a caller can switch between the two by name (zlarf1l is the backward-reflector counterpart of `zlarf1f`).
* -   `tau` is an element of a `Complex128Array` (`tau, offsetTau`), as in `zlarf`.
* -   A negative `strideV` addresses the same logical vector as the stdlib convention: logical element `k` is at `offsetV + k*strideV`. The reference's own `INCV < 0` handling reads outside V (see DIFFERENCES.md).
*
* @module @rreusser/blahpack/lapack/zlarf1l
*
* @example
* import Complex128Array from '@stdlib/array/complex128';
* import zlarf1l from '@rreusser/blahpack/lapack/zlarf1l';
*
* var v = new Complex128Array( [ 0.5, 0.5, 9.0, 9.0 ] ); // v(2) is not read
* var tau = new Complex128Array( [ 1.5, 0.3 ] );
* var C = new Complex128Array( [ 1.0, 0.0, 3.0, 1.0 ] );
* var WORK = new Complex128Array( 1 );
*
* zlarf1l( 'column-major', 'left', 2, 1, v, 1, tau, C, 2, WORK );
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zlarf1l from './zlarf1l.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zlarf1l, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zlarf1l & { strided: typeof strided }} */ ( zlarf1l );
export { strided };
