/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

// Scratch for the helpers that fill the packed result; copied to the outputs on return.
const OUT = new Float64Array( 2 );

const BS = 2.0;
const HALF = 0.5;
const TWO = 2.0;

// Machine constants (invariant — computed once at module load)
const OV = dlamch( 'overflow' );                  // overflow threshold (~1.798e+308)
const UN = dlamch( 'underflow' );                  // underflow threshold (~2.225e-308)
const EPS = dlamch( 'epsilon' );                 // machine epsilon (~1.110e-16)
const BE = BS / ( EPS * EPS );             // rescaling factor
const HALF_OV = HALF * OV;                 // half of overflow threshold
const SCALE_THRESH = UN * BS / EPS;        // underflow rescaling threshold


// FUNCTIONS //

/**
* Internal helper: DLADIV2.
*
* @private
* @param {number} a - a
* @param {number} b - b
* @param {number} c - c
* @param {number} d - d
* @param {number} r - r
* @param {number} t - t
* @returns {number} result
*/
function dladiv2( a, b, c, d, r, t ) {
	let br;
	if ( r !== 0.0 ) {
		br = b * r;
		if ( br !== 0.0 ) {
			return ( a + br ) * t;
		}
		return (a * t) + (( b * t ) * r);
	}
	return ( a + (d * ( b / c )) ) * t;
}

/**
* Internal helper: DLADIV1.
*
* @private
* @param {number} a - a
* @param {number} b - b
* @param {number} c - c
* @param {number} d - d
* @param {Float64Array} out - output array [p, q]
*/
function dladiv1( a, b, c, d, out ) {
	const r = d / c;
	const t = 1.0 / ( c + (d * r) );
	out[ 0 ] = dladiv2( a, b, c, d, r, t );
	out[ 1 ] = dladiv2( b, -a, c, d, r, t );
}


// MAIN //

/**
* Performs complex division in real arithmetic, avoiding unnecessary overflow.
*
* p + i·q = (a + i·b) / (c + i·d)
*
* The algorithm is due to Michael Baudin and Robert L. Smith.
*
* @private
* @param {number} a - real part of numerator
* @param {number} b - imaginary part of numerator
* @param {number} c - real part of denominator
* @param {number} d - imaginary part of denominator
* @param {Float64Array} p - output (length-1 array): `p`
* @param {Float64Array} q - output (length-1 array): the scalars p and q in the above expression
*/
function dladiv( a, b, c, d, p, q ) {
	let aa, bb, cc, dd, s;

	aa = a;
	bb = b;
	cc = c;
	dd = d;
	const ab = maxnum( Math.abs( a ), Math.abs( b ) );
	const cd = maxnum( Math.abs( c ), Math.abs( d ) );
	s = 1.0;

	if ( ab >= HALF_OV ) {
		aa *= HALF;
		bb *= HALF;
		s *= TWO;
	}
	if ( cd >= HALF_OV ) {
		cc *= HALF;
		dd *= HALF;
		s *= HALF;
	}
	if ( ab <= SCALE_THRESH ) {
		aa *= BE;
		bb *= BE;
		s /= BE;
	}
	if ( cd <= SCALE_THRESH ) {
		cc *= BE;
		dd *= BE;
		s *= BE;
	}
	if ( Math.abs( dd ) <= Math.abs( cc ) ) {
		dladiv1( aa, bb, cc, dd, OUT );
	} else {
		dladiv1( bb, aa, dd, cc, OUT );
		OUT[ 1 ] = -OUT[ 1 ];
	}
	OUT[ 0 ] *= s;
	OUT[ 1 ] *= s;
	q[ 0 ] = OUT[ 1 ];
	p[ 0 ] = OUT[ 0 ];
}


// EXPORTS //

export default dladiv;
