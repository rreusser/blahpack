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
* Applies a real elementary reflector H to a real M-by-N matrix C from either the left or the right, where the first element of v is an implicit 1.
*
* `H = I - tau*v*v**T`, with `v(1) = 1`. The first element of `v` is never
* read (nor written), so the caller need not store a 1 there.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Float64Array} v - reflector vector; its first element is not referenced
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
* import dlarf1f from '@rreusser/blahpack/lapack/dlarf1f';
*
* var C = new Float64Array( [ 1.0, 2.0 ] );
* var v = new Float64Array( [ 0.0, 1.0 ] );
* var WORK = new Float64Array( 1 );
*
* dlarf1f.strided( 'left', 2, 1, v, 1, 0, 1.0, C, 1, 2, 0, WORK, 1, 0 );
* // C => <Float64Array>[ -2.0, -1.0 ]
*/
function dlarf1f( side, M, N, v, strideV, offsetV, tau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let lastv, lastc, ix;

	// Not in the reference, which with M = 0 (or N = 0) scans C(0,:) and updates the first row (column) of C; see DIFFERENCES.md.
	if ( M === 0 || N === 0 ) {
		return C;
	}

	const applyLeft = ( side === 'left' );
	lastv = 1;
	lastc = 0;

	if ( tau !== 0.0 ) {
		// Set up variables for scanning V. LASTV begins pointing to the end of V.
		if ( applyLeft ) {
			lastv = M;
		} else {
			lastv = N;
		}
		ix = offsetV + (( lastv - 1 ) * strideV);

		// Look for the last non-zero element in V. V(1) = 1 is implicit and is never accessed.
		while ( lastv > 1 && v[ ix ] === 0.0 ) {
			lastv -= 1;
			ix -= strideV;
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
		if ( lastv === 1 ) {
			// v = 1, so H * C = (1 - tau) * C(1, 1:lastc)
			dscal( lastc, 1.0 - tau, C, strideC2, offsetC );
		} else {
			// w(1:lastc) := C(2:lastv, 1:lastc)**T * v(2:lastv)
			dgemv( 'transpose', lastv - 1, lastc, 1.0, C, strideC1, strideC2, offsetC + strideC1, v, strideV, offsetV + strideV, 0.0, WORK, strideWork, offsetWork );

			// w(1:lastc) += C(1, 1:lastc)**T * v(1) = C(1, 1:lastc)**T
			daxpy( lastc, 1.0, C, strideC2, offsetC, WORK, strideWork, offsetWork );

			// C(1, 1:lastc) := C(...) - tau * v(1) * w(1:lastc)**T = C(...) - tau * w(1:lastc)**T
			daxpy( lastc, -tau, WORK, strideWork, offsetWork, C, strideC2, offsetC );

			// C(2:lastv, 1:lastc) := C(...) - tau * v(2:lastv) * w(1:lastc)**T
			dger( lastv - 1, lastc, -tau, v, strideV, offsetV + strideV, WORK, strideWork, offsetWork, C, strideC1, strideC2, offsetC + strideC1 );
		}
	} else if ( lastv === 1 ) {
		// Form C * H; v = 1, so C * H = (1 - tau) * C(1:lastc, 1)
		dscal( lastc, 1.0 - tau, C, strideC1, offsetC );
	} else {
		// Form C * H

		// w(1:lastc) := C(1:lastc, 2:lastv) * v(2:lastv)
		dgemv( 'no-transpose', lastc, lastv - 1, 1.0, C, strideC1, strideC2, offsetC + strideC2, v, strideV, offsetV + strideV, 0.0, WORK, strideWork, offsetWork );

		// w(1:lastc) += C(1:lastc, 1) * v(1) = C(1:lastc, 1)
		daxpy( lastc, 1.0, C, strideC1, offsetC, WORK, strideWork, offsetWork );

		// C(1:lastc, 1) := C(...) - tau * w(1:lastc) * v(1)**T = C(...) - tau * w(1:lastc)
		daxpy( lastc, -tau, WORK, strideWork, offsetWork, C, strideC1, offsetC );

		// C(1:lastc, 2:lastv) := C(...) - tau * w(1:lastc) * v(2:lastv)**T
		dger( lastc, lastv - 1, -tau, WORK, strideWork, offsetWork, v, strideV, offsetV + strideV, C, strideC1, strideC2, offsetC + strideC2 );
	}
	return C;
}


// EXPORTS //

export default dlarf1f;
