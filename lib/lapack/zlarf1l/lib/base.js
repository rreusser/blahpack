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

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zgerc from '../../../blas/zgerc/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import ilazlr from '../../ilazlr/lib/base.js';
import ilazlc from '../../ilazlc/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };
const NEG_TAU = { 're': 0.0, 'im': 0.0 }; // negTau

const ONE = new Complex128( 1.0, 0.0 );
const ZERO = new Complex128( 0.0, 0.0 );


// MAIN //

/**
* Applies a complex elementary reflector `H = I - tau*v*v^H` to a complex M-by-N matrix C from either the left or the right, where the last element of `v` (element M for a left apply, N for a right apply) is taken to be one and is never read.
*
* If tau = 0, then H is taken to be the unit matrix.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Complex128Array} v - reflector vector; its last element is not referenced
* @param {integer} strideV - stride for v (in complex elements)
* @param {NonNegativeInteger} offsetV - starting index for v (in complex elements)
* @param {Complex128Array} tau - complex scalar
* @param {NonNegativeInteger} offsetTau - starting index for tau (in complex elements)
* @param {Complex128Array} C - matrix, modified in-place
* @param {integer} strideC1 - stride of the first dimension of C (complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (complex elements)
* @param {NonNegativeInteger} offsetC - starting index for C (in complex elements)
* @param {Complex128Array} WORK - workspace
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @returns {Complex128Array} `C`
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zlarf1l from '@rreusser/blahpack/lapack/zlarf1l';
*
* var v = new Complex128Array( [ 0.5, 0.5, 9.0, 9.0 ] ); // v(2) is not read
* var tau = new Complex128Array( [ 1.5, 0.3 ] );
* var C = new Complex128Array( [ 1.0, 0.0, 3.0, 1.0 ] );
* var WORK = new Complex128Array( 1 );
*
* zlarf1l.strided( 'left', 2, 1, v, 1, 0, tau, 0, C, 1, 2, 0, WORK, 1, 0 );
* // C => <Complex128Array>[ ~-0.65, ~-3.45, ~-2.1, ~-0.8 ]
*/
function zlarf1l( side, M, N, v, strideV, offsetV, tau, offsetTau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let firstv, lastv, lastc, wR, wI, cR, cI, vv, sv, iv, ix, iw, ic, i;

	const tauv = reinterpret( tau, 0 );
	const oT = offsetTau * 2;
	const tauR = tauv[ oT ];
	const tauI = tauv[ oT + 1 ];

	// Not in the reference (see DIFFERENCES.md): nothing to apply to an empty C
	if ( M === 0 || N === 0 ) {
		return C;
	}

	const applyLeft = ( side === 'left' );
	firstv = 1;
	lastv = 0;
	lastc = 0;
	iv = offsetV;

	if ( tauR !== 0.0 || tauI !== 0.0 ) {
		// Set up variables for scanning V; LASTV points to the end of V, which is the implicit unit element
		if ( applyLeft ) {
			lastv = M;
		} else {
			lastv = N;
		}

		// Scan V forward from its first logical element for the first non-zero; v(lastv) = 1 is implicit and never read
		vv = reinterpret( v, 0 );
		sv = strideV * 2;
		ix = offsetV * 2;
		while ( lastv > firstv && vv[ ix ] === 0.0 && vv[ ix + 1 ] === 0.0 ) {
			firstv += 1;
			ix += sv;
			iv += strideV;
		}
		if ( applyLeft ) {
			// Scan for the last non-zero column in C(1:lastv,:)
			lastc = ilazlc( lastv, N, C, strideC1, strideC2, offsetC ) + 1;
		} else {
			// Scan for the last non-zero row in C(:,1:lastv)
			lastc = ilazlr( M, lastv, C, strideC1, strideC2, offsetC ) + 1;
		}
	}
	if ( lastc === 0 ) {
		return C;
	}

	NEG_TAU.re = -tauR;
	NEG_TAU.im = -tauI;

	// Index (complex elements) of C(firstv,1) for a left apply and of C(1,firstv) for a right apply:
	const oFirst = offsetC + ( ( firstv - 1 ) * ( ( applyLeft ) ? strideC1 : strideC2 ) );

	// Index of C(lastv,1) (left) or C(1,lastv) (right):
	const oLast = offsetC + ( ( lastv - 1 ) * ( ( applyLeft ) ? strideC1 : strideC2 ) );

	if ( applyLeft ) {
		if ( lastv === firstv ) {
			// v = e(lastv), so C(lastv,1:lastc) := (1 - tau) * C(lastv,1:lastc)
			SCALAR.re = 1.0 - tauR;
			SCALAR.im = 0.0 - tauI;
			zscal( lastc, SCALAR, C, strideC2, oLast );
			return C;
		}
		// w(1:lastc) := C(firstv:lastv-1,1:lastc)^H * v(firstv:lastv-1)
		zgemv( 'conjugate-transpose', lastv - firstv, lastc, ONE, C, strideC1, strideC2, oFirst, v, strideV, iv, ZERO, WORK, strideWork, offsetWork );

		const Cv = reinterpret( C, 0 );
		const Wv = reinterpret( WORK, 0 );
		const sc2 = strideC2 * 2;
		const sw = strideWork * 2;

		// w(1:lastc) += conj( C(lastv,1:lastc) )
		ic = oLast * 2;
		iw = offsetWork * 2;
		for ( i = 0; i < lastc; i++ ) {
			Wv[ iw ] += Cv[ ic ];
			Wv[ iw + 1 ] -= Cv[ ic + 1 ];
			ic += sc2;
			iw += sw;
		}

		// C(lastv,1:lastc) := C(lastv,1:lastc) - tau * conj( w(1:lastc) )
		ic = oLast * 2;
		iw = offsetWork * 2;
		for ( i = 0; i < lastc; i++ ) {
			wR = Wv[ iw ];
			wI = -Wv[ iw + 1 ];
			cR = Cv[ ic ];
			cI = Cv[ ic + 1 ];

			// (tauR + i*tauI) * (wR + i*wI)
			Cv[ ic ] = cR - ( ( tauR * wR ) - ( tauI * wI ) );
			Cv[ ic + 1 ] = cI - ( ( tauR * wI ) + ( tauI * wR ) );
			ic += sc2;
			iw += sw;
		}

		// C(firstv:lastv-1,1:lastc) := C(...) - tau * v(firstv:lastv-1) * w(1:lastc)^H
		zgerc( lastv - firstv, lastc, NEG_TAU, v, strideV, iv, WORK, strideWork, offsetWork, C, strideC1, strideC2, oFirst );
		return C;
	}
	if ( lastv === firstv ) {
		// v = e(lastv), so C(1:lastc,lastv) := (1 - tau) * C(1:lastc,lastv)
		SCALAR.re = 1.0 - tauR;
		SCALAR.im = 0.0 - tauI;
		zscal( lastc, SCALAR, C, strideC1, oLast );
		return C;
	}
	// w(1:lastc) := C(1:lastc,firstv:lastv-1) * v(firstv:lastv-1)
	zgemv( 'no-transpose', lastc, lastv - firstv, ONE, C, strideC1, strideC2, oFirst, v, strideV, iv, ZERO, WORK, strideWork, offsetWork );

	// w(1:lastc) += C(1:lastc,lastv) * v(lastv), with v(lastv) = 1
	zaxpy( lastc, ONE, C, strideC1, oLast, WORK, strideWork, offsetWork );

	// C(1:lastc,lastv) := C(1:lastc,lastv) - tau * w(1:lastc)
	zaxpy( lastc, NEG_TAU, WORK, strideWork, offsetWork, C, strideC1, oLast );

	// C(1:lastc,firstv:lastv-1) := C(...) - tau * w(1:lastc) * v(firstv:lastv-1)^H
	zgerc( lastc, lastv - firstv, NEG_TAU, WORK, strideWork, offsetWork, v, strideV, iv, C, strideC1, strideC2, oFirst );
	return C;
}


// EXPORTS //

export default zlarf1l;
