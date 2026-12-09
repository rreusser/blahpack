/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import mixed from '../../../mixed.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';


// VARIABLES //

// LA_CONSTANTS for double precision:

// Dsafmin = 2^(-1022)

// Dsafmax = 1/dsafmin = 2^1022
const SAFMIN = 2.2250738585072014e-308;
const SAFMAX = 4.49423283715579e+307;
const RTMIN = Math.sqrt( SAFMIN );
const RTMAX_HALF = Math.sqrt( SAFMAX / 2.0 );
const RTMAX_QTR = Math.sqrt( SAFMAX / 4.0 );


// FUNCTIONS //

/**
* Compute |re|^2 + |im|^2.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} sum of squares
*/
function abssq( re, im ) {
	return (re * re) + (im * im);
}


// MAIN //

/**
* Generates a plane rotation with real cosine and complex sine.
*
* ```text
* [  C         S  ] . [ F ]  =  [ R ]
* [ -conjg(S)  C  ]   [ G ]     [ 0 ]
* ```
*
* where C is real and `C**2 + |S|**2 = 1`.
*
* F and G are unchanged on return.
*
* @private
* @param {Complex128Array} f - first component (input only)
* @param {NonNegativeInteger} offsetF - index offset for `f` (in complex elements)
* @param {Complex128Array} g - second component (input only)
* @param {NonNegativeInteger} offsetG - index offset for `g` (in complex elements)
* @param {Float64Array} c - on exit, the real cosine of the rotation
* @param {NonNegativeInteger} offsetC - index offset for `c`
* @param {Complex128Array} s - on exit, the complex sine of the rotation
* @param {NonNegativeInteger} offsetS - index offset for `s` (in complex elements)
* @param {Complex128Array} r - on exit, the complex result
* @param {NonNegativeInteger} offsetR - index offset for `r` (in complex elements)
*/
function zlartg( f, offsetF, g, offsetG, c, offsetC, s, offsetS, r, offsetR ) {
	let fsr, fsi, gsr, gsi, f2, g1, g2, h2, sr, si, rr, ri, t0, t1, t2, cc, d;
	let u, v, w, ngsi;

	// Reinterpret Complex128Array as Float64Array
	const Fv = reinterpret( f, 0 );
	const oF = offsetF * 2;
	const Gv = reinterpret( g, 0 );
	const oG = offsetG * 2;
	const Sv = reinterpret( s, 0 );
	const oS = offsetS * 2;
	const Rv = reinterpret( r, 0 );
	const oR = offsetR * 2;

	const fr = Fv[ oF ];
	const fi = Fv[ oF + 1 ];
	const gr = Gv[ oG ];
	const gi = Gv[ oG + 1 ];
	const ngi = -gi;

	// g == 0
	if ( gr === 0.0 && gi === 0.0 ) {
		c[ offsetC ] = 1.0;
		Sv[ oS ] = 0.0;
		Sv[ oS + 1 ] = 0.0;
		Rv[ oR ] = fr;
		Rv[ oR + 1 ] = fi;
		return;
	}

	// f == 0
	if ( fr === 0.0 && fi === 0.0 ) {
		cc = 0.0;
		if ( gr === 0.0 ) {
			// g is purely imaginary
			d = Math.abs( gi );
			rr = d;
			ri = 0.0;
			sr = mixed.rdivRe( gr, -gi, d );
			si = mixed.rdivIm( gr, -gi, d );
		} else if ( gi === 0.0 ) {
			// g is purely real
			d = Math.abs( gr );
			rr = d;
			ri = 0.0;
			sr = mixed.rdivRe( gr, -gi, d );
			si = mixed.rdivIm( gr, -gi, d );
		} else {
			// g is general complex
			g1 = maxnum( Math.abs( gr ), Math.abs( gi ) );
			if ( g1 > RTMIN && g1 < RTMAX_HALF ) {
				// Unscaled
				g2 = abssq( gr, gi );
				d = Math.sqrt( g2 );
				sr = mixed.rdivRe( gr, -gi, d );
				si = mixed.rdivIm( gr, -gi, d );
				rr = d;
				ri = 0.0;
			} else {
				// Scaled
				u = minnum( SAFMAX, maxnum( SAFMIN, g1 ) );
				gsr = mixed.rdivRe( gr, gi, u );
				gsi = mixed.rdivIm( gr, gi, u );
				g2 = abssq( gsr, gsi );
				d = Math.sqrt( g2 );
				sr = mixed.rdivRe( gsr, -gsi, d );
				si = mixed.rdivIm( gsr, -gsi, d );
				rr = d * u;
				ri = 0.0;
			}
		}
		c[ offsetC ] = cc;
		Sv[ oS ] = sr;
		Sv[ oS + 1 ] = si;
		Rv[ oR ] = rr;
		Rv[ oR + 1 ] = ri;
		return;
	}

	// General case: both f and g are nonzero
	const f1 = maxnum( Math.abs( fr ), Math.abs( fi ) );
	g1 = maxnum( Math.abs( gr ), Math.abs( gi ) );

	if ( f1 > RTMIN && f1 < RTMAX_QTR && g1 > RTMIN && g1 < RTMAX_QTR ) {
		// Unscaled algorithm
		f2 = abssq( fr, fi );
		g2 = abssq( gr, gi );
		h2 = f2 + g2;

		if ( f2 >= h2 * SAFMIN ) {
			cc = Math.sqrt( f2 / h2 );
			rr = mixed.rdivRe( fr, fi, cc );
			ri = mixed.rdivIm( fr, fi, cc );
			if ( f2 > RTMIN && h2 < RTMAX_QTR * 2.0 ) {
				t0 = Math.sqrt( f2 * h2 );

				// S = conjg(g) * (f / sqrt(f2*h2))
				t1 = mixed.rdivRe( fr, fi, t0 );
				t2 = mixed.rdivIm( fr, fi, t0 );

				// conjg(g) = (gr, -gi), multiply by (t1, t2):
				sr = (gr * t1) - (ngi * t2);
				si = (gr * t2) + (ngi * t1);
			} else {
				// S = conjg(g) * (r / h2)
				t0 = mixed.rdivRe( rr, ri, h2 );
				t1 = mixed.rdivIm( rr, ri, h2 );
				sr = (gr * t0) - (ngi * t1);
				si = (gr * t1) + (ngi * t0);
			}
		} else {
			d = Math.sqrt( f2 * h2 );
			cc = f2 / d;
			if ( cc >= SAFMIN ) {
				rr = mixed.rdivRe( fr, fi, cc );
				ri = mixed.rdivIm( fr, fi, cc );
			} else {
				t0 = h2 / d;
				rr = mixed.rmulRe( t0, fr, fi );
				ri = mixed.rmulIm( t0, fr, fi );
			}
			// S = conjg(g) * (f / d)
			t0 = mixed.rdivRe( fr, fi, d );
			t1 = mixed.rdivIm( fr, fi, d );
			sr = (gr * t0) - (ngi * t1);
			si = (gr * t1) + (ngi * t0);
		}
	} else {
		// Scaled algorithm
		u = minnum( SAFMAX, maxnum( maxnum( SAFMIN, f1 ), g1 ) );
		gsr = mixed.rdivRe( gr, gi, u );
		gsi = mixed.rdivIm( gr, gi, u );
		ngsi = -gsi;
		g2 = abssq( gsr, gsi );

		if ( f1 / u < RTMIN ) {
			// f is not well-scaled when scaled by u.
			// Use a different scaling for f.
			v = minnum( SAFMAX, maxnum( SAFMIN, f1 ) );
			w = v / u;
			fsr = mixed.rdivRe( fr, fi, v );
			fsi = mixed.rdivIm( fr, fi, v );
			f2 = abssq( fsr, fsi );
			h2 = (f2 * (w * w)) + g2;
		} else {
			// Use the same scaling for f and g.
			w = 1.0;
			fsr = mixed.rdivRe( fr, fi, u );
			fsi = mixed.rdivIm( fr, fi, u );
			f2 = abssq( fsr, fsi );
			h2 = f2 + g2;
		}

		if ( f2 >= h2 * SAFMIN ) {
			cc = Math.sqrt( f2 / h2 );
			rr = mixed.rdivRe( fsr, fsi, cc );
			ri = mixed.rdivIm( fsr, fsi, cc );
			if ( f2 > RTMIN && h2 < RTMAX_QTR * 2.0 ) {
				t0 = Math.sqrt( f2 * h2 );
				t1 = mixed.rdivRe( fsr, fsi, t0 );
				t2 = mixed.rdivIm( fsr, fsi, t0 );
				sr = (gsr * t1) - (ngsi * t2);
				si = (gsr * t2) + (ngsi * t1);
			} else {
				t0 = mixed.rdivRe( rr, ri, h2 );
				t1 = mixed.rdivIm( rr, ri, h2 );
				sr = (gsr * t0) - (ngsi * t1);
				si = (gsr * t1) + (ngsi * t0);
			}
		} else {
			d = Math.sqrt( f2 * h2 );
			cc = f2 / d;
			if ( cc >= SAFMIN ) {
				rr = mixed.rdivRe( fsr, fsi, cc );
				ri = mixed.rdivIm( fsr, fsi, cc );
			} else {
				t0 = h2 / d;
				rr = mixed.rmulRe( t0, fsr, fsi );
				ri = mixed.rmulIm( t0, fsr, fsi );
			}
			t0 = mixed.rdivRe( fsr, fsi, d );
			t1 = mixed.rdivIm( fsr, fsi, d );
			sr = (gsr * t0) - (ngsi * t1);
			si = (gsr * t1) + (ngsi * t0);
		}
		// Rescale c and r
		cc *= w;
		t0 = rr;
		rr = mixed.rmulRe( u, t0, ri );
		ri = mixed.rmulIm( u, t0, ri );
	}

	c[ offsetC ] = cc;
	Sv[ oS ] = sr;
	Sv[ oS + 1 ] = si;
	Rv[ oR ] = rr;
	Rv[ oR + 1 ] = ri;
}


// EXPORTS //

export default zlartg;
