/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import daxpy from '../../../blas/daxpy/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import dger from '../../../blas/dger/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import iladlr from '../../iladlr/lib/base.js';
import iladlc from '../../iladlc/lib/base.js';


// MAIN //

/**
* Applies a real elementary reflector H to a real M-by-N matrix C from either the left or the right, where the last element of v is an implicit 1.
*
* `H = I - tau*v*v**T`, with `v(lastv) = 1` (`lastv = M` for `'left'`, `N` for
* `'right'`). The last element of `v` is never read (nor written), so the
* caller need not store a 1 there.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Float64Array} v - reflector vector; its last element is not referenced
* @param {integer} strideV - stride for v
* @param {NonNegativeInteger} offsetV - starting index for v
* @param {number} tau - scalar factor
* @param {Float64Array} C - matrix, modified in-place
* @param {integer} strideC1 - stride of first dimension of C
* @param {integer} strideC2 - stride of second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Float64Array} WORK - workspace array
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {Float64Array} `C`
*
* @example
* import dlarf1l from '@rreusser/blahpack/lapack/dlarf1l';
*
* var C = new Float64Array( [ 1.0, 2.0 ] );
* var v = new Float64Array( [ 1.0, 0.0 ] );
* var WORK = new Float64Array( 1 );
*
* dlarf1l.strided( 'left', 2, 1, v, 1, 0, 1.0, C, 1, 2, 0, WORK, 1, 0 );
* // C => <Float64Array>[ -2.0, -1.0 ]
*/
function dlarf1l( side, M, N, v, strideV, offsetV, tau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let firstv, lastv, lastc, ix;

	const applyLeft = ( side === 'left' );

	// FIRSTV and LASTV are 1-based, as in the reference
	firstv = 1;
	lastv = 0;
	lastc = 0;
	ix = offsetV;

	if ( tau !== 0.0 ) {
		// Set up variables for scanning V. LASTV points to the end of V.
		if ( applyLeft ) {
			lastv = M;
		} else {
			lastv = N;
		}

		// Look for the first non-zero element in V. V(lastv) = 1 is implicit and is never accessed.
		while ( lastv > firstv && v[ ix ] === 0.0 ) {
			firstv += 1;
			ix += strideV;
		}

		if ( applyLeft ) {
			// Scan for the last non-zero column in C(1:lastv,:)
			lastc = iladlc( lastv, N, C, strideC1, strideC2, offsetC ) + 1;
		} else {
			// Scan for the last non-zero row in C(:,1:lastv)
			lastc = iladlr( M, lastv, C, strideC1, strideC2, offsetC ) + 1;
		}
	}

	if ( lastc === 0 ) {
		return C;
	}

	if ( applyLeft ) {
		// Form H * C
		if ( lastv > 0 ) {
			if ( lastv === firstv ) {
				// v = e(lastv), so H * C = (1 - tau) * C(lastv, 1:lastc)
				dscal( lastc, 1.0 - tau, C, strideC2, offsetC + (( firstv - 1 ) * strideC1) );
			} else {
				// w(1:lastc) := C(firstv:lastv-1, 1:lastc)**T * v(firstv:lastv-1)
				dgemv( 'transpose', lastv - firstv, lastc, 1.0, C, strideC1, strideC2, offsetC + (( firstv - 1 ) * strideC1), v, strideV, ix, 0.0, WORK, strideWork, offsetWork );

				// w(1:lastc) += C(lastv, 1:lastc)**T * v(lastv) = C(lastv, 1:lastc)**T
				daxpy( lastc, 1.0, C, strideC2, offsetC + (( lastv - 1 ) * strideC1), WORK, strideWork, offsetWork );

				// C(lastv, 1:lastc) := C(...) - tau * v(lastv) * w(1:lastc)**T = C(...) - tau * w(1:lastc)**T
				daxpy( lastc, -tau, WORK, strideWork, offsetWork, C, strideC2, offsetC + (( lastv - 1 ) * strideC1) );

				// C(firstv:lastv-1, 1:lastc) := C(...) - tau * v(firstv:lastv-1) * w(1:lastc)**T
				dger( lastv - firstv, lastc, -tau, v, strideV, ix, WORK, strideWork, offsetWork, C, strideC1, strideC2, offsetC + (( firstv - 1 ) * strideC1) );
			}
		}
	} else if ( lastv > 0 ) {
		// Form C * H
		if ( lastv === firstv ) {
			// v = e(lastv), so C * H = (1 - tau) * C(1:lastc, lastv). The reference scales C(1:lastc, 1) here; see DIFFERENCES.md.
			dscal( lastc, 1.0 - tau, C, strideC1, offsetC + (( lastv - 1 ) * strideC2) );
		} else {
			// w(1:lastc) := C(1:lastc, firstv:lastv-1) * v(firstv:lastv-1)
			dgemv( 'no-transpose', lastc, lastv - firstv, 1.0, C, strideC1, strideC2, offsetC + (( firstv - 1 ) * strideC2), v, strideV, ix, 0.0, WORK, strideWork, offsetWork );

			// w(1:lastc) += C(1:lastc, lastv) * v(lastv) = C(1:lastc, lastv)
			daxpy( lastc, 1.0, C, strideC1, offsetC + (( lastv - 1 ) * strideC2), WORK, strideWork, offsetWork );

			// C(1:lastc, lastv) := C(...) - tau * w(1:lastc) * v(lastv)**T = C(...) - tau * w(1:lastc)
			daxpy( lastc, -tau, WORK, strideWork, offsetWork, C, strideC1, offsetC + (( lastv - 1 ) * strideC2) );

			// C(1:lastc, firstv:lastv-1) := C(...) - tau * w(1:lastc) * v(firstv:lastv-1)**T
			dger( lastc, lastv - firstv, -tau, WORK, strideWork, offsetWork, v, strideV, ix, C, strideC1, strideC2, offsetC + (( firstv - 1 ) * strideC2) );
		}
	}
	return C;
}


// EXPORTS //

export default dlarf1l;
