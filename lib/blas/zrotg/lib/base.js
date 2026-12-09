/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-statements, max-depth */

// MODULES //

const FLOAT64_SMALLEST_NORMAL = 2.2250738585072014e-308;
import { maxnum, minnum, reinterpret } from '../../../util.js';
import cmplx from '../../../cmplx.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const SAFMIN = FLOAT64_SMALLEST_NORMAL; // 2^(-1022) ~ 2.225e-308
const SAFMAX = 1.0 / SAFMIN;           // 2^1022 ~ 4.494e+307
const RTMIN = Math.sqrt( SAFMIN );      // 2^(-511) ~ 1.491e-154


// FUNCTIONS //

/**
* Returns `re*re + im*im` without complex abs overhead.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} sum of squares
*/
function abssq( re, im ) {
	return ( re * re ) + ( im * im );
}


// MAIN //

/**
* Constructs a Givens plane rotation with real cosine and complex sine.
*
* The rotation is defined such that:
*
* ```text
* [  c         s ] [ a ] = [ r ]
* [ -conjg(s)  c ] [ b ]   [ 0 ]
* ```
*
* where `c` is real, `s` is complex, and `c**2 + conjg(s)*s = 1`.
*
* Based on Anderson E. (2017), Algorithm 978: Safe Scaling in the Level 1
* BLAS, ACM Trans Math Softw 44:1-28.
*
* @private
* @param {Complex128Array} a - on entry, complex scalar `a`; on exit, overwritten with `r`
* @param {NonNegativeInteger} offsetA - index offset for `a` (in complex elements)
* @param {Complex128Array} b - complex scalar `b` (input only)
* @param {NonNegativeInteger} offsetB - index offset for `b` (in complex elements)
* @param {Float64Array} c - on exit, the real cosine of the rotation
* @param {NonNegativeInteger} offsetC - index offset for `c`
* @param {Complex128Array} s - on exit, the complex sine of the rotation
* @param {NonNegativeInteger} offsetS - index offset for `s` (in complex elements)
*/
function zrotg( a, offsetA, b, offsetB, c, offsetC, s, offsetS ) {
	let rtmax, fsRe, fsIm, gsRe, gsIm, rRe, rIm, qRe, qIm, f2, g1, g2, h2, cc, d, u, v, w;

	// Reinterpret Complex128Array as Float64Array
	const Av = reinterpret( a, 0 );
	const oA = offsetA * 2;
	const Bv = reinterpret( b, 0 );
	const oB = offsetB * 2;
	const Sv = reinterpret( s, 0 );
	const oS = offsetS * 2;

	const fRe = Av[ oA ];
	const fIm = Av[ oA + 1 ];
	const gRe = Bv[ oB ];
	const gIm = Bv[ oB + 1 ];

	// Case 1: g == 0
	if ( gRe === 0.0 && gIm === 0.0 ) {
		c[ offsetC ] = 1.0;
		Sv[ oS ] = 0.0;
		Sv[ oS + 1 ] = 0.0;

		// R = f (a already contains f)
		return;
	}

	// Case 2: f == 0
	if ( fRe === 0.0 && fIm === 0.0 ) {
		c[ offsetC ] = 0.0;

		if ( gRe === 0.0 ) {
			// G is pure imaginary: R = ABS( AIMAG( G ) ) is COMPLEX, so S = CONJG( G ) / R is a complex division
			d = Math.abs( gIm );
			cmplx.divTo( Sv, oS, gRe, -gIm, d, 0.0 );
		} else if ( gIm === 0.0 ) {
			// G is pure real: S = CONJG( G ) / R, a complex division as above
			d = Math.abs( gRe );
			cmplx.divTo( Sv, oS, gRe, -gIm, d, 0.0 );
		} else {
			g1 = maxnum( Math.abs( gRe ), Math.abs( gIm ) );
			rtmax = Math.sqrt( SAFMAX / 2.0 );

			if ( g1 > RTMIN && g1 < rtmax ) {
				// Unscaled: S = CONJG( G ) / D
				g2 = abssq( gRe, gIm );
				d = Math.sqrt( g2 );
				Sv[ oS ] = mixed.rdivRe( gRe, -gIm, d );
				Sv[ oS + 1 ] = mixed.rdivIm( gRe, -gIm, d );
			} else {
				// Scaled: GS = G / U, S = CONJG( GS ) / D
				u = minnum( SAFMAX, maxnum( SAFMIN, g1 ) );
				gsRe = mixed.rdivRe( gRe, gIm, u );
				gsIm = mixed.rdivIm( gRe, gIm, u );
				g2 = abssq( gsRe, gsIm );
				d = Math.sqrt( g2 );
				Sv[ oS ] = mixed.rdivRe( gsRe, -gsIm, d );
				Sv[ oS + 1 ] = mixed.rdivIm( gsRe, -gsIm, d );
				d *= u;
			}
		}
		Av[ oA ] = d;
		Av[ oA + 1 ] = 0.0;
		return;
	}

	// Case 3: both f and g are nonzero
	const f1 = maxnum( Math.abs( fRe ), Math.abs( fIm ) );
	g1 = maxnum( Math.abs( gRe ), Math.abs( gIm ) );
	rtmax = Math.sqrt( SAFMAX / 4.0 );

	if ( f1 > RTMIN && f1 < rtmax && g1 > RTMIN && g1 < rtmax ) {
		// Unscaled algorithm
		f2 = abssq( fRe, fIm );
		g2 = abssq( gRe, gIm );
		h2 = f2 + g2;

		if ( f2 >= h2 * SAFMIN ) {
			cc = Math.sqrt( f2 / h2 );

			// R = F / C
			rRe = mixed.rdivRe( fRe, fIm, cc );
			rIm = mixed.rdivIm( fRe, fIm, cc );
			rtmax *= 2.0;

			if ( f2 > RTMIN && h2 < rtmax ) {
				// S = CONJG( G ) * ( F / SQRT( F2*H2 ) )
				d = Math.sqrt( f2 * h2 );
				qRe = mixed.rdivRe( fRe, fIm, d );
				qIm = mixed.rdivIm( fRe, fIm, d );
			} else {
				// S = CONJG( G ) * ( R / H2 )
				qRe = mixed.rdivRe( rRe, rIm, h2 );
				qIm = mixed.rdivIm( rRe, rIm, h2 );
			}
		} else {
			d = Math.sqrt( f2 * h2 );
			cc = f2 / d;

			if ( cc >= SAFMIN ) {
				// R = F / C
				rRe = mixed.rdivRe( fRe, fIm, cc );
				rIm = mixed.rdivIm( fRe, fIm, cc );
			} else {
				// R = F * ( H2 / D )
				rRe = mixed.rmulRe( h2 / d, fRe, fIm );
				rIm = mixed.rmulIm( h2 / d, fRe, fIm );
			}
			// S = CONJG( G ) * ( F / D )
			qRe = mixed.rdivRe( fRe, fIm, d );
			qIm = mixed.rdivIm( fRe, fIm, d );
		}
		// S = CONJG( G ) * Q, a complex product
		Sv[ oS ] = ( gRe * qRe ) - ( -gIm * qIm );
		Sv[ oS + 1 ] = ( gRe * qIm ) + ( -gIm * qRe );
		c[ offsetC ] = cc;
		Av[ oA ] = rRe;
		Av[ oA + 1 ] = rIm;
	} else {
		// Scaled algorithm: GS = G / U
		u = minnum( SAFMAX, maxnum( maxnum( SAFMIN, f1 ), g1 ) );
		gsRe = mixed.rdivRe( gRe, gIm, u );
		gsIm = mixed.rdivIm( gRe, gIm, u );
		g2 = abssq( gsRe, gsIm );

		if ( f1 / u < RTMIN ) {
			// F is not well-scaled by u; use separate scaling: FS = F / V
			v = minnum( SAFMAX, maxnum( SAFMIN, f1 ) );
			w = v / u;
			fsRe = mixed.rdivRe( fRe, fIm, v );
			fsIm = mixed.rdivIm( fRe, fIm, v );
			f2 = abssq( fsRe, fsIm );

			// H2 = F2*W**2 + G2: W**2 is formed first
			h2 = ( f2 * ( w * w ) ) + g2;
		} else {
			// Same scaling for f and g: FS = F / U
			w = 1.0;
			fsRe = mixed.rdivRe( fRe, fIm, u );
			fsIm = mixed.rdivIm( fRe, fIm, u );
			f2 = abssq( fsRe, fsIm );
			h2 = f2 + g2;
		}

		if ( f2 >= h2 * SAFMIN ) {
			cc = Math.sqrt( f2 / h2 );

			// R = FS / C
			rRe = mixed.rdivRe( fsRe, fsIm, cc );
			rIm = mixed.rdivIm( fsRe, fsIm, cc );
			rtmax *= 2.0;

			if ( f2 > RTMIN && h2 < rtmax ) {
				// S = CONJG( GS ) * ( FS / SQRT( F2*H2 ) )
				d = Math.sqrt( f2 * h2 );
				qRe = mixed.rdivRe( fsRe, fsIm, d );
				qIm = mixed.rdivIm( fsRe, fsIm, d );
			} else {
				// S = CONJG( GS ) * ( R / H2 )
				qRe = mixed.rdivRe( rRe, rIm, h2 );
				qIm = mixed.rdivIm( rRe, rIm, h2 );
			}
		} else {
			d = Math.sqrt( f2 * h2 );
			cc = f2 / d;

			if ( cc >= SAFMIN ) {
				// R = FS / C
				rRe = mixed.rdivRe( fsRe, fsIm, cc );
				rIm = mixed.rdivIm( fsRe, fsIm, cc );
			} else {
				// R = FS * ( H2 / D )
				rRe = mixed.rmulRe( h2 / d, fsRe, fsIm );
				rIm = mixed.rmulIm( h2 / d, fsRe, fsIm );
			}
			// S = CONJG( GS ) * ( FS / D )
			qRe = mixed.rdivRe( fsRe, fsIm, d );
			qIm = mixed.rdivIm( fsRe, fsIm, d );
		}
		// S = CONJG( GS ) * Q, a complex product
		Sv[ oS ] = ( gsRe * qRe ) - ( -gsIm * qIm );
		Sv[ oS + 1 ] = ( gsRe * qIm ) + ( -gsIm * qRe );

		// Rescale c and r: C = C*W, R = R*U
		c[ offsetC ] = cc * w;
		Av[ oA ] = mixed.rmulRe( u, rRe, rIm );
		Av[ oA + 1 ] = mixed.rmulIm( u, rRe, rIm );
	}
}


// EXPORTS //

export default zrotg;
