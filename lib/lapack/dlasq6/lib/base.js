/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, new-cap */

// MODULES //

import { minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// MAIN //

/**
* Computes one dqds transform in ping-pong form without a shift.
*
* ## Notes
*
* -   I0 and N0 are 0-based indices (CONVENTIONS S12).
* -   Z is a flat array of length >= 4*(N0+1) storing interleaved q/e values.
* -   PP is 0 for ping, 1 for pong.
* -   The routine modifies Z in-place and returns output scalars as an object.
*
* @private
* @param {integer} i0 - first index (0-based)
* @param {integer} n0 - last index (0-based)
* @param {Float64Array} z - input/output array
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {integer} pp - ping-pong flag (0 or 1)
* @param {Float64Array} dmin - output (length-1 array): minimum value of d
* @param {Float64Array} dmin1 - output (length-1 array): minimum value of d, excluding D( N0 )
* @param {Float64Array} dmin2 - output (length-1 array): minimum value of d, excluding D( N0 ) and D( N0-1 )
* @param {Float64Array} dn - output (length-1 array): d(N0), the last value of d
* @param {Float64Array} dnm1 - output (length-1 array): d(N0-1)
* @param {Float64Array} dnm2 - output (length-1 array): d(N0-2)
*/
function dlasq6( i0, n0, z, strideZ, offsetZ, pp, dmin, dmin1, dmin2, dn, dnm1, dnm2 ) {
	let emin, dminLocal, temp, j4p2, j4, d;

	// i0 and n0 are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	i0 += 1;
	n0 += 1;

	// The reference's Z( k ) (1-based) is z[ oz + ( k * strideZ ) ]. Indexing directly, rather than through accessor closures, leaves V8 its inlining budget for the calls that need it.
	const oz = offsetZ - strideZ;

	// Quick return; like the reference, leave the outputs as they are...
	if ( ( n0 - i0 - 1 ) <= 0 ) {
		return;
	}

	const safmin = dlamch( 'safe-minimum' );

	j4 = ( 4 * i0 ) + pp - 3;
	emin = z[ oz + ( ( j4 + 4 ) * strideZ ) ];
	d = z[ oz + ( j4 * strideZ ) ];
	dminLocal = d;

	if ( pp === 0 ) {
		for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = d + z[ oz + ( ( j4 - 1 ) * strideZ ) ];
			if ( z[ oz + ( ( j4 - 2 ) * strideZ ) ] === 0.0 ) {
				z[ oz + ( j4 * strideZ ) ] = 0.0;
				d = z[ oz + ( ( j4 + 1 ) * strideZ ) ];
				dminLocal = d;
				emin = 0.0;
			} else if ( ( safmin * z[ oz + ( ( j4 + 1 ) * strideZ ) ] < z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) &&
				( safmin * z[ oz + ( ( j4 - 2 ) * strideZ ) ] < z[ oz + ( ( j4 + 1 ) * strideZ ) ] ) ) {
				temp = z[ oz + ( ( j4 + 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ];
				z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 - 1 ) * strideZ ) ] * temp;
				d *= temp;
			} else {
				z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( z[ oz + ( ( j4 - 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
				d = z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			}
			dminLocal = minnum( dminLocal, d );
			emin = minnum( emin, z[ oz + ( j4 * strideZ ) ] );
		}
	} else {
		for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
			z[ oz + ( ( j4 - 3 ) * strideZ ) ] = d + z[ oz + ( j4 * strideZ ) ];
			if ( z[ oz + ( ( j4 - 3 ) * strideZ ) ] === 0.0 ) {
				z[ oz + ( ( j4 - 1 ) * strideZ ) ] = 0.0;
				d = z[ oz + ( ( j4 + 2 ) * strideZ ) ];
				dminLocal = d;
				emin = 0.0;
			} else if ( ( safmin * z[ oz + ( ( j4 + 2 ) * strideZ ) ] < z[ oz + ( ( j4 - 3 ) * strideZ ) ] ) &&
				( safmin * z[ oz + ( ( j4 - 3 ) * strideZ ) ] < z[ oz + ( ( j4 + 2 ) * strideZ ) ] ) ) {
				temp = z[ oz + ( ( j4 + 2 ) * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ];
				z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( j4 * strideZ ) ] * temp;
				d *= temp;
			} else {
				z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( z[ oz + ( j4 * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ] );
				d = z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 3 ) * strideZ ) ] );
			}
			dminLocal = minnum( dminLocal, d );
			emin = minnum( emin, z[ oz + ( ( j4 - 1 ) * strideZ ) ] );
		}
	}

	// Unroll last two steps...
	dnm2[ 0 ] = d;
	dmin2[ 0 ] = dminLocal;
	j4 = ( 4 * ( n0 - 2 ) ) - pp;
	j4p2 = j4 + ( 2 * pp ) - 1;
	z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm2[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
	if ( z[ oz + ( ( j4 - 2 ) * strideZ ) ] === 0.0 ) {
		z[ oz + ( j4 * strideZ ) ] = 0.0;
		dnm1[ 0 ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ];
		dminLocal = dnm1[ 0 ];
		emin = 0.0;
	} else if ( ( safmin * z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] < z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) &&
		( safmin * z[ oz + ( ( j4 - 2 ) * strideZ ) ] < z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] ) ) {
		temp = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ];
		z[ oz + ( j4 * strideZ ) ] = z[ oz + ( j4p2 * strideZ ) ] * temp;
		dnm1[ 0 ] = dnm2[ 0 ] * temp;
	} else {
		z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
		dnm1[ 0 ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm2[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
	}
	dminLocal = minnum( dminLocal, dnm1[ 0 ] );

	dmin1[ 0 ] = dminLocal;
	j4 += 4;
	j4p2 = j4 + ( 2 * pp ) - 1;
	z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm1[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
	if ( z[ oz + ( ( j4 - 2 ) * strideZ ) ] === 0.0 ) {
		z[ oz + ( j4 * strideZ ) ] = 0.0;
		dn[ 0 ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ];
		dminLocal = dn[ 0 ];
		emin = 0.0;
	} else if ( ( safmin * z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] < z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) &&
		( safmin * z[ oz + ( ( j4 - 2 ) * strideZ ) ] < z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] ) ) {
		temp = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ];
		z[ oz + ( j4 * strideZ ) ] = z[ oz + ( j4p2 * strideZ ) ] * temp;
		dn[ 0 ] = dnm1[ 0 ] * temp;
	} else {
		z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
		dn[ 0 ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm1[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
	}
	dminLocal = minnum( dminLocal, dn[ 0 ] );

	z[ oz + ( ( j4 + 2 ) * strideZ ) ] = dn[ 0 ];
	z[ oz + ( ( (4 * n0) - pp ) * strideZ ) ] = emin;

	dmin[ 0 ] = dminLocal;
}


// EXPORTS //

export default dlasq6;
