/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements, max-len, max-params, max-lines-per-function */

// MODULES //

import { hypot, imag, maxnum, real, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import cmplx from '../../../cmplx.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const HALF = 0.5;
const FOUR = 4.0;
const EPS = dlamch( 'epsilon' );
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Applies one step of incremental condition estimation for complex matrices.
*
* @private
* @param {('largest-singular-value'|'smallest-singular-value')} job - specifies whether to estimate the largest or smallest singular value (`largest-singular-value` or `smallest-singular-value`)
* @param {NonNegativeInteger} j - length of X and W
* @param {Complex128Array} x - input vector x
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {number} sest - estimated singular value of L
* @param {Complex128Array} w - input vector w
* @param {integer} strideW - stride for `w` (in complex elements)
* @param {NonNegativeInteger} offsetW - starting index for `w` (in complex elements)
* @param {Complex128} gamma - diagonal element gamma
* @param {Float64Array} sestpr - output: `sestpr[0]` receives the updated singular value estimate
* @param {Complex128Array} s - output: receives the sine
* @param {NonNegativeInteger} offsetS - index of the sine in `s`
* @param {Complex128Array} c - output: receives the cosine
* @param {NonNegativeInteger} offsetC - index of the cosine in `c`
*/
function zlaic1( job, j, x, strideX, offsetX, sest, w, strideW, offsetW, gamma, sestpr, s, offsetS, c, offsetC ) {
	const sView = reinterpret( s, 0 );
	const cView = reinterpret( c, 0 );
	const os = offsetS * 2;
	const oc = offsetC * 2;
	let cosineR, cosineI, sineR, sineI, norma, zeta1, zeta2, test, tmp, scl, cr;
	let s1, s2, tR, tI, uR, uI, b, t;

	const gammaR = real( gamma );
	const gammaI = imag( gamma );

	// alpha = zdotc( j, x, 1, w, 1 ) — conjugate dot product
	zdotcAssign( j, x, strideX, offsetX, w, strideW, offsetW, DOT, 0 );
	const alphaR = DOT[ 0 ];
	const alphaI = DOT[ 1 ];

	const absalp = hypot( alphaR, alphaI );
	const absgam = hypot( gammaR, gammaI );
	const absest = Math.abs( sest );

	if ( job === 'largest-singular-value' ) {
		// Estimating largest singular value

		if ( sest === ZERO ) {
			s1 = maxnum( absgam, absalp );
			if ( s1 === ZERO ) {
				sView[ os ] = ZERO;
				sView[ os + 1 ] = ZERO;
				cView[ oc ] = ONE;
				cView[ oc + 1 ] = ZERO;
				sestpr[ 0 ] = ZERO;
			} else {
				// s = alpha / s1
				tR = mixed.rdivRe( alphaR, alphaI, s1 );
				tI = mixed.rdivIm( alphaR, alphaI, s1 );

				// c = gamma / s1
				cosineR = mixed.rdivRe( gammaR, gammaI, s1 );
				cosineI = mixed.rdivIm( gammaR, gammaI, s1 );

				// tmp = sqrt( s*conj(s) + c*conj(c) ) = sqrt(|s|^2 + |c|^2)
				tmp = Math.sqrt( ( (tR * tR) + (tI * tI) ) + ( (cosineR * cosineR) + (cosineI * cosineI) ) );
				sView[ os ] = mixed.rdivRe( tR, tI, tmp );
				sView[ os + 1 ] = mixed.rdivIm( tR, tI, tmp );
				cView[ oc ] = mixed.rdivRe( cosineR, cosineI, tmp );
				cView[ oc + 1 ] = mixed.rdivIm( cosineR, cosineI, tmp );
				sestpr[ 0 ] = s1 * tmp;
			}
			return;
		}
		if ( absgam <= EPS * absest ) {
			sView[ os ] = ONE;
			sView[ os + 1 ] = ZERO;
			cView[ oc ] = ZERO;
			cView[ oc + 1 ] = ZERO;
			tmp = maxnum( absest, absalp );
			s1 = absest / tmp;
			s2 = absalp / tmp;
			sestpr[ 0 ] = tmp * Math.sqrt( (s1 * s1) + (s2 * s2) );
			return;
		}
		if ( absalp <= EPS * absest ) {
			s1 = absgam;
			s2 = absest;
			if ( s1 <= s2 ) {
				sView[ os ] = ONE;
				sView[ os + 1 ] = ZERO;
				cView[ oc ] = ZERO;
				cView[ oc + 1 ] = ZERO;
				sestpr[ 0 ] = s2;
			} else {
				sView[ os ] = ZERO;
				sView[ os + 1 ] = ZERO;
				cView[ oc ] = ONE;
				cView[ oc + 1 ] = ZERO;
				sestpr[ 0 ] = s1;
			}
			return;
		}
		if ( absest <= EPS * absalp || absest <= EPS * absgam ) {
			s1 = absgam;
			s2 = absalp;
			if ( s1 <= s2 ) {
				tmp = s1 / s2;
				scl = Math.sqrt( ONE + (tmp * tmp) );
				sestpr[ 0 ] = s2 * scl;

				// s = (alpha / s2) / scl
				uR = mixed.rdivRe( alphaR, alphaI, s2 );
				uI = mixed.rdivIm( alphaR, alphaI, s2 );
				sView[ os ] = mixed.rdivRe( uR, uI, scl );
				sView[ os + 1 ] = mixed.rdivIm( uR, uI, scl );

				// c = (gamma / s2) / scl
				uR = mixed.rdivRe( gammaR, gammaI, s2 );
				uI = mixed.rdivIm( gammaR, gammaI, s2 );
				cView[ oc ] = mixed.rdivRe( uR, uI, scl );
				cView[ oc + 1 ] = mixed.rdivIm( uR, uI, scl );
			} else {
				tmp = s2 / s1;
				scl = Math.sqrt( ONE + (tmp * tmp) );
				sestpr[ 0 ] = s1 * scl;

				// s = (alpha / s1) / scl
				uR = mixed.rdivRe( alphaR, alphaI, s1 );
				uI = mixed.rdivIm( alphaR, alphaI, s1 );
				sView[ os ] = mixed.rdivRe( uR, uI, scl );
				sView[ os + 1 ] = mixed.rdivIm( uR, uI, scl );

				// c = (gamma / s1) / scl
				uR = mixed.rdivRe( gammaR, gammaI, s1 );
				uI = mixed.rdivIm( gammaR, gammaI, s1 );
				cView[ oc ] = mixed.rdivRe( uR, uI, scl );
				cView[ oc + 1 ] = mixed.rdivIm( uR, uI, scl );
			}
			return;
		}

		// Normal case
		zeta1 = absalp / absest;
		zeta2 = absgam / absest;

		b = (ONE - (zeta1 * zeta1) - (zeta2 * zeta2)) * HALF;
		cr = zeta1 * zeta1;
		if ( b > ZERO ) {
			// T = DBLE( C / ( B+SQRT( B*B+C ) ) ), C complex ( cr, 0 ): a complex division; the imaginary parts of the real-plus-complex sums are dropped by DBLE
			t = cmplx.divTo( CDIV, 0, cr, 0.0, b + Math.sqrt( (b * b) + cr ), 0.0 )[ 0 ];
		} else {
			t = Math.sqrt( (b * b) + cr ) - b;
		}

		// Sine = -( (alpha / absest) / t ): Fortran's unary minus binds looser than /
		uR = mixed.rdivRe( alphaR, alphaI, absest );
		uI = mixed.rdivIm( alphaR, alphaI, absest );
		sineR = -mixed.rdivRe( uR, uI, t );
		sineI = -mixed.rdivIm( uR, uI, t );

		// Cosine = -( (gamma / absest) / (1 + t) )
		uR = mixed.rdivRe( gammaR, gammaI, absest );
		uI = mixed.rdivIm( gammaR, gammaI, absest );
		cosineR = -mixed.rdivRe( uR, uI, ONE + t );
		cosineI = -mixed.rdivIm( uR, uI, ONE + t );

		// tmp = sqrt( sine*conj(sine) + cosine*conj(cosine) )
		tmp = Math.sqrt( ( (sineR * sineR) + (sineI * sineI) ) + ( (cosineR * cosineR) + (cosineI * cosineI) ) );

		sView[ os ] = mixed.rdivRe( sineR, sineI, tmp );
		sView[ os + 1 ] = mixed.rdivIm( sineR, sineI, tmp );
		cView[ oc ] = mixed.rdivRe( cosineR, cosineI, tmp );
		cView[ oc + 1 ] = mixed.rdivIm( cosineR, cosineI, tmp );
		sestpr[ 0 ] = Math.sqrt( t + ONE ) * absest;
		return;
	}
	if ( job === 'smallest-singular-value' ) {
		// Estimating smallest singular value

		if ( sest === ZERO ) {
			sestpr[ 0 ] = ZERO;
			if ( maxnum( absgam, absalp ) === ZERO ) {
				sineR = ONE;
				sineI = ZERO;
				cosineR = ZERO;
				cosineI = ZERO;
			} else {
				// Sine = -conj(gamma), cosine = conj(alpha)
				sineR = -gammaR;
				sineI = gammaI;
				cosineR = alphaR;
				cosineI = -alphaI;
			}
			s1 = maxnum( hypot( sineR, sineI ), hypot( cosineR, cosineI ) );

			// s = sine / s1
			tR = mixed.rdivRe( sineR, sineI, s1 );
			tI = mixed.rdivIm( sineR, sineI, s1 );

			// c = cosine / s1
			uR = mixed.rdivRe( cosineR, cosineI, s1 );
			uI = mixed.rdivIm( cosineR, cosineI, s1 );

			// tmp = sqrt( s*conj(s) + c*conj(c) )
			tmp = Math.sqrt( ( (tR * tR) + (tI * tI) ) + ( (uR * uR) + (uI * uI) ) );
			sView[ os ] = mixed.rdivRe( tR, tI, tmp );
			sView[ os + 1 ] = mixed.rdivIm( tR, tI, tmp );
			cView[ oc ] = mixed.rdivRe( uR, uI, tmp );
			cView[ oc + 1 ] = mixed.rdivIm( uR, uI, tmp );
			return;
		}
		if ( absgam <= EPS * absest ) {
			sView[ os ] = ZERO;
			sView[ os + 1 ] = ZERO;
			cView[ oc ] = ONE;
			cView[ oc + 1 ] = ZERO;
			sestpr[ 0 ] = absgam;
			return;
		}
		if ( absalp <= EPS * absest ) {
			s1 = absgam;
			s2 = absest;
			if ( s1 <= s2 ) {
				sView[ os ] = ZERO;
				sView[ os + 1 ] = ZERO;
				cView[ oc ] = ONE;
				cView[ oc + 1 ] = ZERO;
				sestpr[ 0 ] = s1;
			} else {
				sView[ os ] = ONE;
				sView[ os + 1 ] = ZERO;
				cView[ oc ] = ZERO;
				cView[ oc + 1 ] = ZERO;
				sestpr[ 0 ] = s2;
			}
			return;
		}
		if ( absest <= EPS * absalp || absest <= EPS * absgam ) {
			s1 = absgam;
			s2 = absalp;
			if ( s1 <= s2 ) {
				tmp = s1 / s2;
				scl = Math.sqrt( ONE + (tmp * tmp) );
				sestpr[ 0 ] = absest * (tmp / scl);

				// s = -( (conj(gamma) / s2) / scl ): Fortran's unary minus binds looser than /
				uR = mixed.rdivRe( gammaR, -gammaI, s2 );
				uI = mixed.rdivIm( gammaR, -gammaI, s2 );
				sView[ os ] = -mixed.rdivRe( uR, uI, scl );
				sView[ os + 1 ] = -mixed.rdivIm( uR, uI, scl );

				// c = (conj(alpha) / s2) / scl
				uR = mixed.rdivRe( alphaR, -alphaI, s2 );
				uI = mixed.rdivIm( alphaR, -alphaI, s2 );
				cView[ oc ] = mixed.rdivRe( uR, uI, scl );
				cView[ oc + 1 ] = mixed.rdivIm( uR, uI, scl );
			} else {
				tmp = s2 / s1;
				scl = Math.sqrt( ONE + (tmp * tmp) );
				sestpr[ 0 ] = absest / scl;

				// s = -( (conj(gamma) / s1) / scl ): Fortran's unary minus binds looser than /
				uR = mixed.rdivRe( gammaR, -gammaI, s1 );
				uI = mixed.rdivIm( gammaR, -gammaI, s1 );
				sView[ os ] = -mixed.rdivRe( uR, uI, scl );
				sView[ os + 1 ] = -mixed.rdivIm( uR, uI, scl );

				// c = (conj(alpha) / s1) / scl
				uR = mixed.rdivRe( alphaR, -alphaI, s1 );
				uI = mixed.rdivIm( alphaR, -alphaI, s1 );
				cView[ oc ] = mixed.rdivRe( uR, uI, scl );
				cView[ oc + 1 ] = mixed.rdivIm( uR, uI, scl );
			}
			return;
		}

		// Normal case
		zeta1 = absalp / absest;
		zeta2 = absgam / absest;

		norma = maxnum( ONE + (zeta1 * zeta1) + (zeta1 * zeta2), (zeta1 * zeta2) + (zeta2 * zeta2) );

		// See if root is closer to zero or to one
		test = ONE + (TWO * (zeta1 - zeta2) * (zeta1 + zeta2));
		if ( test >= ZERO ) {
			// Root is close to zero, compute directly
			b = ((zeta1 * zeta1) + (zeta2 * zeta2) + ONE) * HALF;
			cr = zeta2 * zeta2;

			// T = DBLE( C / ( B+SQRT( ABS( B*B-C ) ) ) ), C complex ( cr, 0 ) over a real denominator
			t = mixed.rdivRe( cr, 0.0, b + Math.sqrt( Math.abs( (b * b) - cr ) ) );

			// Sine = (alpha / absest) / (1 - t)
			uR = mixed.rdivRe( alphaR, alphaI, absest );
			uI = mixed.rdivIm( alphaR, alphaI, absest );
			sineR = mixed.rdivRe( uR, uI, ONE - t );
			sineI = mixed.rdivIm( uR, uI, ONE - t );

			// Cosine = -( (gamma / absest) / t )
			uR = mixed.rdivRe( gammaR, gammaI, absest );
			uI = mixed.rdivIm( gammaR, gammaI, absest );
			cosineR = -mixed.rdivRe( uR, uI, t );
			cosineI = -mixed.rdivIm( uR, uI, t );

			sestpr[ 0 ] = Math.sqrt( t + (FOUR * EPS * EPS * norma) ) * absest;
		} else {
			// Root is closer to one, shift by that amount
			b = ((zeta2 * zeta2) + (zeta1 * zeta1) - ONE) * HALF;
			cr = zeta1 * zeta1;
			if ( b >= ZERO ) {
				// T = DBLE( -( C / ( B+SQRT( B*B+C ) ) ) ), C complex ( cr, 0 ): a complex division; the imaginary parts of the real-plus-complex sums are dropped by DBLE
				t = -cmplx.divTo( CDIV, 0, cr, 0.0, b + Math.sqrt( (b * b) + cr ), 0.0 )[ 0 ];
			} else {
				t = b - Math.sqrt( (b * b) + cr );
			}

			// Sine = -( (alpha / absest) / t ): Fortran's unary minus binds looser than /
			uR = mixed.rdivRe( alphaR, alphaI, absest );
			uI = mixed.rdivIm( alphaR, alphaI, absest );
			sineR = -mixed.rdivRe( uR, uI, t );
			sineI = -mixed.rdivIm( uR, uI, t );

			// Cosine = -( (gamma / absest) / (1 + t) )
			uR = mixed.rdivRe( gammaR, gammaI, absest );
			uI = mixed.rdivIm( gammaR, gammaI, absest );
			cosineR = -mixed.rdivRe( uR, uI, ONE + t );
			cosineI = -mixed.rdivIm( uR, uI, ONE + t );

			sestpr[ 0 ] = Math.sqrt( ONE + t + (FOUR * EPS * EPS * norma) ) * absest;
		}

		// tmp = sqrt( sine*conj(sine) + cosine*conj(cosine) )
		tmp = Math.sqrt( ( (sineR * sineR) + (sineI * sineI) ) + ( (cosineR * cosineR) + (cosineI * cosineI) ) );
		sView[ os ] = mixed.rdivRe( sineR, sineI, tmp );
		sView[ os + 1 ] = mixed.rdivIm( sineR, sineI, tmp );
		cView[ oc ] = mixed.rdivRe( cosineR, cosineI, tmp );
		cView[ oc + 1 ] = mixed.rdivIm( cosineR, cosineI, tmp );
	}
}


// EXPORTS //

export default zlaic1;
