/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements */

// MODULES //

import { real, imag } from '../../../util.js';
import zdrscl from '../../zdrscl/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

const ZERO = 0.0;
const ONE = 1.0;

// Safe minimum: smallest normalized double-precision number (DLAMCH('S'))
const SAFMIN = 2.2250738585072014e-308;
const SAFMAX = ONE / SAFMIN;

// Overflow threshold (DLAMCH('O'))
const OV = 1.7976931348623157e+308;


// MAIN //

/**
* Multiplies an n-element complex vector by the reciprocal of a complex scalar.
*
* The computation is done without overflow or underflow as long as the final
* result `x/a` does not overflow or underflow.
*
* @private
* @param {NonNegativeInteger} N - number of elements
* @param {Complex128} a - complex scalar divisor
* @param {Complex128Array} x - input/output complex vector
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @returns {Complex128Array} input array
*/
function zrscl( N, a, x, strideX, offsetX ) {
	let ur, ui;

	if ( N <= 0 ) {
		return x;
	}

	// Extract real and imaginary parts of the scalar a
	const ar = real( a );
	const ai = imag( a );
	const absr = Math.abs( ar );
	const absi = Math.abs( ai );

	if ( ai === ZERO ) {
		// If alpha is real, delegate to ZDRSCL
		zdrscl( N, ar, x, strideX, offsetX );
	} else if ( ar === ZERO ) {
		// If alpha has a zero real part, follow the same overflow/underflow
		// Rules as if alpha were real, but multiply by -i/|ai|
		if ( absi > SAFMAX ) {
			zdscal( N, SAFMIN, x, strideX, offsetX );
			SCALAR.re = ZERO;
			SCALAR.im = -SAFMAX / ai;
			zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
		} else if ( absi < SAFMIN ) {
			SCALAR.re = ZERO;
			SCALAR.im = -SAFMIN / ai;
			zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
			zdscal( N, SAFMAX, x, strideX, offsetX );
		} else {
			SCALAR.re = ZERO;
			SCALAR.im = -ONE / ai;
			zscal( N, SCALAR, x, strideX, offsetX );
		}
	} else {
		// General complex case.
		// The following numbers are the inverse of the real and imaginary
		// Parts of 1/alpha. NaNs are only possible if either AR or AI is NaN,
		// Or both AR and AI are infinite.
		ur = ar + ( ai * ( ai / ar ) );
		ui = ai + ( ar * ( ar / ai ) );

		if ( Math.abs( ur ) < SAFMIN || Math.abs( ui ) < SAFMIN ) {
			// Both AR and AI are very small
			SCALAR.re = SAFMIN / ur;
			SCALAR.im = -SAFMIN / ui;
			zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
			zdscal( N, SAFMAX, x, strideX, offsetX );
		} else if ( Math.abs( ur ) > SAFMAX || Math.abs( ui ) > SAFMAX ) {
			if ( absr > OV || absi > OV ) {
				// NB: This branch requires AR or AI > OV (Infinity).
				// Both a.real and a.imag are Inf. No need for scaling.
				SCALAR.re = ONE / ur;
				SCALAR.im = -ONE / ui;
				zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
			} else {
				zdscal( N, SAFMIN, x, strideX, offsetX );
				if ( Math.abs( ur ) > OV || Math.abs( ui ) > OV ) {
					// Infs were generated. We do proper scaling to avoid them.
					if ( absr >= absi ) {
						ur = ( SAFMIN * ar ) + ( SAFMIN * ( ai * ( ai / ar ) ) ); // eslint-disable-line max-len
						ui = ( SAFMIN * ai ) + ( ar * ( ( SAFMIN * ar ) / ai ) ); // eslint-disable-line max-len
					} else {
						ur = ( SAFMIN * ar ) + ( ai * ( ( SAFMIN * ai ) / ar ) ); // eslint-disable-line max-len
						ui = ( SAFMIN * ai ) + ( SAFMIN * ( ar * ( ar / ai ) ) ); // eslint-disable-line max-len
					}
					SCALAR.re = ONE / ur;
					SCALAR.im = -ONE / ui;
					zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
				} else {
					SCALAR.re = SAFMAX / ur;
					SCALAR.im = -SAFMAX / ui;
					zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
				}
			}
		} else {
			SCALAR.re = ONE / ur;
			SCALAR.im = -ONE / ui;
			zscal( N, SCALAR, x, strideX, offsetX ); // eslint-disable-line max-len
		}
	}
	return x;
}


// EXPORTS //

export default zrscl;
