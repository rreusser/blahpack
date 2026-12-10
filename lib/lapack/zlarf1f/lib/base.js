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
* Applies a complex elementary reflector `H = I - tau*v*v^H` to a complex M-by-N matrix C from either the left or the right, where the first element of `v` is taken to be one and is never read.
*
* If tau = 0, then H is taken to be the unit matrix.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Complex128Array} v - reflector vector; its first element is not referenced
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
* import zlarf1f from '@rreusser/blahpack/lapack/zlarf1f';
*
* var v = new Complex128Array( [ 9.0, 9.0, 0.5, 0.5 ] ); // v(1) is not read
* var tau = new Complex128Array( [ 1.5, 0.3 ] );
* var C = new Complex128Array( [ 1.0, 0.0, 3.0, 1.0 ] );
* var WORK = new Complex128Array( 1 );
*
* zlarf1f.strided( 'left', 2, 1, v, 1, 0, tau, 0, C, 1, 2, 0, WORK, 1, 0 );
* // C => <Complex128Array>[ ~-3.8, ~0.6, ~0.3, ~-1.1 ]
*/
function zlarf1f( side, M, N, v, strideV, offsetV, tau, offsetTau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let lastv, lastc, wR, wI, cR, cI, vv, sv, ix, iw, ic, i;

	const tauv = reinterpret( tau, 0 );
	const oT = offsetTau * 2;
	const tauR = tauv[ oT ];
	const tauI = tauv[ oT + 1 ];

	// Not in the reference (see DIFFERENCES.md): nothing to apply to an empty C
	if ( M === 0 || N === 0 ) {
		return C;
	}

	const applyLeft = ( side === 'left' );
	lastv = 1;
	lastc = 0;

	if ( tauR !== 0.0 || tauI !== 0.0 ) {
		// Set up variables for scanning V; LASTV begins pointing to the end of V
		if ( applyLeft ) {
			lastv = M;
		} else {
			lastv = N;
		}

		// Logical element `lastv` (1-based) of v, whatever the sign of the stride:
		vv = reinterpret( v, 0 );
		sv = strideV * 2;
		ix = ( offsetV * 2 ) + ( ( lastv - 1 ) * sv );

		// Look for the last non-zero element in V; v(1) = 1 is implicit and never read
		while ( lastv > 1 && vv[ ix ] === 0.0 && vv[ ix + 1 ] === 0.0 ) {
			lastv -= 1;
			ix -= sv;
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

	if ( applyLeft ) {
		if ( lastv === 1 ) {
			// v = 1, so C(1,1:lastc) := (1 - tau) * C(1,1:lastc)
			SCALAR.re = 1.0 - tauR;
			SCALAR.im = 0.0 - tauI;
			zscal( lastc, SCALAR, C, strideC2, offsetC );
			return C;
		}
		// w(1:lastc) := C(2:lastv,1:lastc)^H * v(2:lastv)
		zgemv( 'conjugate-transpose', lastv - 1, lastc, ONE, C, strideC1, strideC2, offsetC + strideC1, v, strideV, offsetV + strideV, ZERO, WORK, strideWork, offsetWork );

		const Cv = reinterpret( C, 0 );
		const Wv = reinterpret( WORK, 0 );
		const sc2 = strideC2 * 2;
		const sw = strideWork * 2;

		// w(1:lastc) += conj( C(1,1:lastc) )
		ic = offsetC * 2;
		iw = offsetWork * 2;
		for ( i = 0; i < lastc; i++ ) {
			Wv[ iw ] += Cv[ ic ];
			Wv[ iw + 1 ] -= Cv[ ic + 1 ];
			ic += sc2;
			iw += sw;
		}

		// C(1,1:lastc) := C(1,1:lastc) - tau * conj( w(1:lastc) )
		ic = offsetC * 2;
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

		// C(2:lastv,1:lastc) := C(...) - tau * v(2:lastv) * w(1:lastc)^H
		zgerc( lastv - 1, lastc, NEG_TAU, v, strideV, offsetV + strideV, WORK, strideWork, offsetWork, C, strideC1, strideC2, offsetC + strideC1 );
		return C;
	}
	if ( lastv === 1 ) {
		// v = 1, so C(1:lastc,1) := (1 - tau) * C(1:lastc,1)
		SCALAR.re = 1.0 - tauR;
		SCALAR.im = 0.0 - tauI;
		zscal( lastc, SCALAR, C, strideC1, offsetC );
		return C;
	}
	// w(1:lastc) := C(1:lastc,2:lastv) * v(2:lastv)
	zgemv( 'no-transpose', lastc, lastv - 1, ONE, C, strideC1, strideC2, offsetC + strideC2, v, strideV, offsetV + strideV, ZERO, WORK, strideWork, offsetWork );

	// w(1:lastc) += C(1:lastc,1) * v(1), with v(1) = 1
	zaxpy( lastc, ONE, C, strideC1, offsetC, WORK, strideWork, offsetWork );

	// C(1:lastc,1) := C(1:lastc,1) - tau * w(1:lastc)
	zaxpy( lastc, NEG_TAU, WORK, strideWork, offsetWork, C, strideC1, offsetC );

	// C(1:lastc,2:lastv) := C(...) - tau * w(1:lastc) * v(2:lastv)^H
	zgerc( lastc, lastv - 1, NEG_TAU, WORK, strideWork, offsetWork, v, strideV, offsetV + strideV, C, strideC1, strideC2, offsetC + strideC2 );
	return C;
}


// EXPORTS //

export default zlarf1f;
