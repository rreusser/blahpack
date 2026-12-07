/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-statements, camelcase */

// MODULES //

import { real, imag, reinterpret, hypot } from '../../../util.js';
import cmplx from '../../../cmplx.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const THRESH = 0.1;
const SCRATCH = new Float64Array( 2 );


// FUNCTIONS //

/**
* Compute complex modulus: `|re + im*i|`.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} absolute value
*/
function cabs( re, im ) {
	return hypot( re, im );
}


// MAIN //

/**
* Compute the eigenvalues and eigenvectors of a 2-by-2 complex symmetric matrix.
*
* The matrix is `((A, B); (B, C))`. RT1 is the eigenvalue of larger absolute
* value, RT2 of smaller absolute value. If the eigenvectors are computed, then
* `(CS1, SN1)` is the unit eigenvector for RT1, and EVSCAL is the scaling
* factor applied to make the eigenvector matrix orthonormal.
*
* If EVSCAL is zero, the eigenvectors were not computed (the norm of the
* eigenvector matrix was below the threshold or the matrix could not be
* diagonalized).
*
* @private
* @param {Complex128} a - the (1,1) element of the input matrix
* @param {Complex128} b - the (1,2) and (2,1) element of the input matrix
* @param {Complex128} c - the (2,2) element of the input matrix
* @param {Complex128Array} rt1 - output (length-1 array): the eigenvalue of larger modulus
* @param {NonNegativeInteger} offsetRt1 - starting index for `rt1` (in complex elements)
* @param {Complex128Array} rt2 - output (length-1 array): the eigenvalue of smaller modulus
* @param {NonNegativeInteger} offsetRt2 - starting index for `rt2` (in complex elements)
* @param {Complex128Array} evscal - output (length-1 array): the complex value by which the eigenvector matrix was scaled to make it orthonormal
* @param {NonNegativeInteger} offsetEvscal - starting index for `evscal` (in complex elements)
* @param {Complex128Array} cs1 - output (length-1 array): `cs1`
* @param {NonNegativeInteger} offsetCs1 - starting index for `cs1` (in complex elements)
* @param {Complex128Array} sn1 - output (length-1 array): if EVSCAL .NE
* @param {NonNegativeInteger} offsetSn1 - starting index for `sn1` (in complex elements)
*/
function zlaesy( a, b, c, rt1, offsetRt1, rt2, offsetRt2, evscal, offsetEvscal, cs1, offsetCs1, sn1, offsetSn1 ) {
	const rt1v = reinterpret( rt1, 0 );
	const rt2v = reinterpret( rt2, 0 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1v = reinterpret( sn1, 0 );
	let invTabs, evnorm, sn1sqr, sn1sqi, sn1sr, sn1si, sn1r, sn1i, rt1r, rt1i, rt2r, rt2i, babs, tabs, tmpr, tmpi, sumr;
	let sumi, ss2r, ss2i, tz2r, tz2i, bz2r, bz2i, tzr, tzi, bzr, bzi, sr, si;
	let tr, ti, z;
	let evscalr = 0.0;
	let evscali = 0.0;
	let cs1r = 0.0;
	let cs1i = 0.0;
	let setEvscal = true;
	let setCs1 = true;

	const ar = real( a );
	const ai = imag( a );
	const br = real( b );
	const bi = imag( b );
	const cr = real( c );
	const ci = imag( c );

	// Special case: the matrix is actually diagonal.

	// To avoid divide by zero later, we treat this case separately.
	if ( cabs( br, bi ) === 0.0 ) {
		rt1r = ar;
		rt1i = ai;
		rt2r = cr;
		rt2i = ci;
		if ( cabs( rt1r, rt1i ) < cabs( rt2r, rt2i ) ) {
			// Swap RT1 and RT2
			tmpr = rt1r;
			tmpi = rt1i;
			rt1r = rt2r;
			rt1i = rt2i;
			rt2r = tmpr;
			rt2i = tmpi;
			cs1r = 0.0;
			cs1i = 0.0;
			sn1r = 1.0;
			sn1i = 0.0;
		} else {
			cs1r = 1.0;
			cs1i = 0.0;
			sn1r = 0.0;
			sn1i = 0.0;
		}
		// The reference does not assign EVSCAL here.
		setEvscal = false;
	} else {
		// Compute the eigenvalues and eigenvectors.
		// The characteristic equation is:
		//   lambda^2 - (A+C)*lambda + (A*C - B*B)
		// We solve it using the quadratic formula.

		// S = (A + C) * 0.5
		// gfortran multiplies by a real H as by ( H, +0 ): ( x*H - y*0, x*0 + y*H ), which keeps
		// the reference's signed zeros where the componentwise ( x*H, y*H ) does not (ticket 0152).
		sumr = ar + cr;
		sumi = ai + ci;
		sr = mixed.rmulRe( 0.5, sumr, sumi );
		si = mixed.rmulIm( 0.5, sumr, sumi );

		// T = (A - C) * 0.5
		sumr = ar - cr;
		sumi = ai - ci;
		tr = mixed.rmulRe( 0.5, sumr, sumi );
		ti = mixed.rmulIm( 0.5, sumr, sumi );

		// Take the square root carefully to avoid over/under flow.
		babs = cabs( br, bi );
		tabs = cabs( tr, ti );
		z = Math.max( babs, tabs );
		if ( z > 0.0 ) {
			// T = Z * SQRT( (T/Z)**2 + (B/Z)**2 )

			// T/Z is complex / real: gfortran divides by ( Z, +0 )
			cmplx.divTo( SCRATCH, 0, tr, ti, z, 0.0 );
			tzr = SCRATCH[ 0 ];
			tzi = SCRATCH[ 1 ];

			// B/Z is complex / real: gfortran divides by ( Z, +0 )
			cmplx.divTo( SCRATCH, 0, br, bi, z, 0.0 );
			bzr = SCRATCH[ 0 ];
			bzi = SCRATCH[ 1 ];

			// (T/Z)**2 = (tzr + tzi*i)^2 = (tzr^2 - tzi^2) + 2*tzr*tzi*i
			tz2r = (tzr * tzr) - (tzi * tzi);
			tz2i = 2.0 * tzr * tzi;

			// (B/Z)**2 = (bzr + bzi*i)^2 = (bzr^2 - bzi^2) + 2*bzr*bzi*i
			bz2r = (bzr * bzr) - (bzi * bzi);
			bz2i = 2.0 * bzr * bzi;

			// Sum = (T/Z)**2 + (B/Z)**2
			sumr = tz2r + bz2r;
			sumi = tz2i + bz2i;

			// T = Z * sqrt(sum)
			cmplx.sqrtTo( SCRATCH, 0, sumr, sumi );
			tr = mixed.rmulRe( z, SCRATCH[ 0 ], SCRATCH[ 1 ] );
			ti = mixed.rmulIm( z, SCRATCH[ 0 ], SCRATCH[ 1 ] );
		}

		// Compute the two eigenvalues: RT1 = S + T, RT2 = S - T
		rt1r = sr + tr;
		rt1i = si + ti;
		rt2r = sr - tr;
		rt2i = si - ti;

		// Exchange if necessary so RT1 has greater magnitude
		if ( cabs( rt1r, rt1i ) < cabs( rt2r, rt2i ) ) {
			tmpr = rt1r;
			tmpi = rt1i;
			rt1r = rt2r;
			rt1i = rt2i;
			rt2r = tmpr;
			rt2i = tmpi;
		}

		// SN1 = (RT1 - A) / B (complex division)
		cmplx.divTo( SCRATCH, 0, rt1r - ar, rt1i - ai, br, bi );
		sn1r = SCRATCH[ 0 ];
		sn1i = SCRATCH[ 1 ];

		// Compute T = SQRT(CONE + SN1*SN1) for eigenvector normalization
		tabs = cabs( sn1r, sn1i );
		if ( tabs > 1.0 ) {
			// T = TABS * SQRT( (1/TABS)**2 + (SN1/TABS)**2 )
			// Overflow-safe: scale by 1/TABS before squaring
			invTabs = 1.0 / tabs;
			cmplx.divTo( SCRATCH, 0, sn1r, sn1i, tabs, 0.0 );
			sn1sr = SCRATCH[ 0 ];
			sn1si = SCRATCH[ 1 ];

			// (SN1/TABS)**2 = (sn1sr + sn1si*i)^2
			ss2r = (sn1sr * sn1sr) - (sn1si * sn1si);
			ss2i = 2.0 * sn1sr * sn1si;

			// Sum = (1/TABS)**2 + (SN1/TABS)**2
			// A real plus a complex is ( r + x, 0 + y ): +0 where y is -0.
			cmplx.sqrtTo( SCRATCH, 0, (invTabs * invTabs) + ss2r, 0.0 + ss2i );
			tr = mixed.rmulRe( tabs, SCRATCH[ 0 ], SCRATCH[ 1 ] );
			ti = mixed.rmulIm( tabs, SCRATCH[ 0 ], SCRATCH[ 1 ] );
		} else {
			// T = SQRT(CONE + SN1*SN1)

			// SN1*SN1 = (sn1r + sn1i*i)^2
			sn1sqr = (sn1r * sn1r) - (sn1i * sn1i);
			sn1sqi = 2.0 * sn1r * sn1i;

			// CONE + SN1*SN1 = (1 + sn1sqr) + sn1sqi*i
			cmplx.sqrtTo( SCRATCH, 0, 1.0 + sn1sqr, 0.0 + sn1sqi );
			tr = SCRATCH[ 0 ];
			ti = SCRATCH[ 1 ];
		}

		evnorm = cabs( tr, ti );
		if ( evnorm >= THRESH ) {
			// EVSCAL = CONE / T (complex division)
			cmplx.divTo( SCRATCH, 0, 1.0, 0.0, tr, ti );
			evscalr = SCRATCH[ 0 ];
			evscali = SCRATCH[ 1 ];

			// CS1 = EVSCAL
			cs1r = evscalr;
			cs1i = evscali;

			// SN1 = SN1 * EVSCAL (complex multiply, safe to inline)
			tmpr = (sn1r * evscalr) - (sn1i * evscali);
			tmpi = (sn1r * evscali) + (sn1i * evscalr);
			sn1r = tmpr;
			sn1i = tmpi;
		} else {
			// The reference sets only EVSCAL: SN1 keeps ( RT1 - A ) / B, and CS1 is not assigned.
			evscalr = 0.0;
			evscali = 0.0;
			setCs1 = false;
		}
	}

	rt1v[ offsetRt1 * 2 ] = rt1r;
	rt1v[ ( offsetRt1 * 2 ) + 1 ] = rt1i;
	rt2v[ offsetRt2 * 2 ] = rt2r;
	rt2v[ ( offsetRt2 * 2 ) + 1 ] = rt2i;
	if ( setEvscal ) {
		evscalv[ offsetEvscal * 2 ] = evscalr;
		evscalv[ ( offsetEvscal * 2 ) + 1 ] = evscali;
	}
	if ( setCs1 ) {
		cs1v[ offsetCs1 * 2 ] = cs1r;
		cs1v[ ( offsetCs1 * 2 ) + 1 ] = cs1i;
	}
	sn1v[ offsetSn1 * 2 ] = sn1r;
	sn1v[ ( offsetSn1 * 2 ) + 1 ] = sn1i;
}


// EXPORTS //

export default zlaesy;
