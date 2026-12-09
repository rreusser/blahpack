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


// MAIN //

/**
* Computes one dqds transform in ping-pong form with a shift.
*
* ## Notes
*
* -   I0 and N0 are 1-based indices (Fortran convention).
* -   Z is a flat array of length >= 4*N0 storing interleaved q/e values.
* -   PP is 0 for ping, 1 for pong.
* -   The routine modifies Z in-place and returns output scalars as an object.
*
* @private
* @param {integer} i0 - first index (1-based)
* @param {integer} n0 - last index (1-based)
* @param {Float64Array} z - input/output array
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {integer} pp - ping-pong flag (0 or 1)
* @param {number} tau - shift value
* @param {number} sigma - accumulated shift
* @param {Float64Array} dmin - output (length-1 array): minimum value of d
* @param {Float64Array} dmin1 - output (length-1 array): minimum value of d, excluding D( N0 )
* @param {Float64Array} dmin2 - output (length-1 array): minimum value of d, excluding D( N0 ) and D( N0-1 )
* @param {Float64Array} dn - output (length-1 array): d(N0), the last value of d
* @param {Float64Array} dnm1 - output (length-1 array): d(N0-1)
* @param {Float64Array} dnm2 - output (length-1 array): d(N0-2)
* @param {boolean} ieee - flag for IEEE arithmetic
* @param {number} eps - machine epsilon
*/
function dlasq5( i0, n0, z, strideZ, offsetZ, pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee, eps ) {
	let emin, dminLocal, temp, j4p2, j4, d;

	// Quick return...
	if ( ( n0 - i0 - 1 ) <= 0 ) {
		dmin[ 0 ] = 0.0;
		dmin1[ 0 ] = 0.0;
		dmin2[ 0 ] = 0.0;
		dn[ 0 ] = 0.0;
		dnm1[ 0 ] = 0.0;
		dnm2[ 0 ] = 0.0;
		return;
	}

	const dthresh = eps * ( sigma + tau );

	// The reference's Z( k ) (1-based) is z[ oz + ( k * strideZ ) ]. Indexing directly, rather than through accessor closures, leaves V8 its inlining budget for minnum in the sweeps (docs/nan-minmax.md).
	const oz = offsetZ - strideZ;
	if ( tau < dthresh * 0.5 ) {
		tau = 0.0;
	}

	if ( tau === 0.0 ) {
		// tau is zero (or was set to zero) — version that sets d's to zero if small enough
		j4 = ( 4 * i0 ) + pp - 3;
		emin = z[ oz + ( ( j4 + 4 ) * strideZ ) ];
		d = z[ oz + ( j4 * strideZ ) ] - tau;
		dminLocal = d;
		dmin1[ 0 ] = -z[ oz + ( j4 * strideZ ) ];

		if ( ieee ) {
			// Code for IEEE arithmetic...
			if ( pp === 0 ) {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 2 ) * strideZ ) ] = d + z[ oz + ( ( j4 - 1 ) * strideZ ) ];
					temp = z[ oz + ( ( j4 + 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ];
					d = ( d * temp ) - tau;
					if ( d < dthresh ) {
						d = 0.0;
					}
					dminLocal = minnum( dminLocal, d );
					z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 - 1 ) * strideZ ) ] * temp;
					emin = minnum( z[ oz + ( j4 * strideZ ) ], emin );
				}
			} else {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 3 ) * strideZ ) ] = d + z[ oz + ( j4 * strideZ ) ];
					temp = z[ oz + ( ( j4 + 2 ) * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ];
					d = ( d * temp ) - tau;
					if ( d < dthresh ) {
						d = 0.0;
					}
					dminLocal = minnum( dminLocal, d );
					z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( j4 * strideZ ) ] * temp;
					emin = minnum( z[ oz + ( ( j4 - 1 ) * strideZ ) ], emin );
				}
			}

			// Unroll last two steps...
			dnm2[ 0 ] = d;
			dmin2[ 0 ] = dminLocal;
			j4 = ( 4 * ( n0 - 2 ) ) - pp;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm2[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dnm1[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm2[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dnm1[ 0 ] );

			dmin1[ 0 ] = dminLocal;
			j4 += 4;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm1[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dn[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm1[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dn[ 0 ] );
		} else {
			// Code for non IEEE arithmetic...
			if ( pp === 0 ) {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 2 ) * strideZ ) ] = d + z[ oz + ( ( j4 - 1 ) * strideZ ) ];
					if ( d < 0.0 ) {
						dmin[ 0 ] = dminLocal;
						dmin2[ 0 ] = 0.0;
						dn[ 0 ] = 0.0;
						dnm1[ 0 ] = 0.0;
						dnm2[ 0 ] = 0.0;
						return;
					}
					z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( z[ oz + ( ( j4 - 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
					d = ( z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
					if ( d < dthresh ) {
						d = 0.0;
					}
					dminLocal = minnum( dminLocal, d );
					emin = minnum( emin, z[ oz + ( j4 * strideZ ) ] );
				}
			} else {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 3 ) * strideZ ) ] = d + z[ oz + ( j4 * strideZ ) ];
					if ( d < 0.0 ) {
						dmin[ 0 ] = dminLocal;
						dmin2[ 0 ] = 0.0;
						dn[ 0 ] = 0.0;
						dnm1[ 0 ] = 0.0;
						dnm2[ 0 ] = 0.0;
						return;
					}
					z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( z[ oz + ( j4 * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ] );
					d = ( z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 3 ) * strideZ ) ] ) ) - tau;
					if ( d < dthresh ) {
						d = 0.0;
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
			if ( dnm2[ 0 ] < 0.0 ) {
				dmin[ 0 ] = dminLocal;
				dn[ 0 ] = 0.0;
				dnm1[ 0 ] = 0.0;
				return;
			}
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dnm1[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm2[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dnm1[ 0 ] );

			dmin1[ 0 ] = dminLocal;
			j4 += 4;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm1[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			if ( dnm1[ 0 ] < 0.0 ) {
				dmin[ 0 ] = dminLocal;
				dn[ 0 ] = 0.0;
				return;
			}
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dn[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm1[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dn[ 0 ] );
		}
	} else {
		j4 = ( 4 * i0 ) + pp - 3;
		emin = z[ oz + ( ( j4 + 4 ) * strideZ ) ];
		d = z[ oz + ( j4 * strideZ ) ] - tau;
		dminLocal = d;
		dmin1[ 0 ] = -z[ oz + ( j4 * strideZ ) ];

		if ( ieee ) {
			// Code for IEEE arithmetic...
			if ( pp === 0 ) {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 2 ) * strideZ ) ] = d + z[ oz + ( ( j4 - 1 ) * strideZ ) ];
					temp = z[ oz + ( ( j4 + 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ];
					d = ( d * temp ) - tau;
					dminLocal = minnum( dminLocal, d );
					z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 - 1 ) * strideZ ) ] * temp;
					emin = minnum( z[ oz + ( j4 * strideZ ) ], emin );
				}
			} else {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 3 ) * strideZ ) ] = d + z[ oz + ( j4 * strideZ ) ];
					temp = z[ oz + ( ( j4 + 2 ) * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ];
					d = ( d * temp ) - tau;
					dminLocal = minnum( dminLocal, d );
					z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( j4 * strideZ ) ] * temp;
					emin = minnum( z[ oz + ( ( j4 - 1 ) * strideZ ) ], emin );
				}
			}

			// Unroll last two steps...
			dnm2[ 0 ] = d;
			dmin2[ 0 ] = dminLocal;
			j4 = ( 4 * ( n0 - 2 ) ) - pp;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm2[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dnm1[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm2[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dnm1[ 0 ] );

			dmin1[ 0 ] = dminLocal;
			j4 += 4;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm1[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dn[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm1[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dn[ 0 ] );
		} else {
			// Code for non IEEE arithmetic...
			if ( pp === 0 ) {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 2 ) * strideZ ) ] = d + z[ oz + ( ( j4 - 1 ) * strideZ ) ];
					if ( d < 0.0 ) {
						dmin[ 0 ] = dminLocal;
						dmin2[ 0 ] = 0.0;
						dn[ 0 ] = 0.0;
						dnm1[ 0 ] = 0.0;
						dnm2[ 0 ] = 0.0;
						return;
					}
					z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( z[ oz + ( ( j4 - 1 ) * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
					d = ( z[ oz + ( ( j4 + 1 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
					dminLocal = minnum( dminLocal, d );
					emin = minnum( emin, z[ oz + ( j4 * strideZ ) ] );
				}
			} else {
				for ( j4 = 4 * i0; j4 <= 4 * ( n0 - 3 ); j4 += 4 ) {
					z[ oz + ( ( j4 - 3 ) * strideZ ) ] = d + z[ oz + ( j4 * strideZ ) ];
					if ( d < 0.0 ) {
						dmin[ 0 ] = dminLocal;
						dmin2[ 0 ] = 0.0;
						dn[ 0 ] = 0.0;
						dnm1[ 0 ] = 0.0;
						dnm2[ 0 ] = 0.0;
						return;
					}
					z[ oz + ( ( j4 - 1 ) * strideZ ) ] = z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( z[ oz + ( j4 * strideZ ) ] / z[ oz + ( ( j4 - 3 ) * strideZ ) ] );
					d = ( z[ oz + ( ( j4 + 2 ) * strideZ ) ] * ( d / z[ oz + ( ( j4 - 3 ) * strideZ ) ] ) ) - tau;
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
			if ( dnm2[ 0 ] < 0.0 ) {
				dmin[ 0 ] = dminLocal;
				dn[ 0 ] = 0.0;
				dnm1[ 0 ] = 0.0;
				return;
			}
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dnm1[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm2[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dnm1[ 0 ] );

			dmin1[ 0 ] = dminLocal;
			j4 += 4;
			j4p2 = j4 + ( 2 * pp ) - 1;
			z[ oz + ( ( j4 - 2 ) * strideZ ) ] = dnm1[ 0 ] + z[ oz + ( j4p2 * strideZ ) ];
			if ( dnm1[ 0 ] < 0.0 ) {
				dmin[ 0 ] = dminLocal;
				dn[ 0 ] = 0.0;
				return;
			}
			z[ oz + ( j4 * strideZ ) ] = z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( z[ oz + ( j4p2 * strideZ ) ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] );
			dn[ 0 ] = ( z[ oz + ( ( j4p2 + 2 ) * strideZ ) ] * ( dnm1[ 0 ] / z[ oz + ( ( j4 - 2 ) * strideZ ) ] ) ) - tau;
			dminLocal = minnum( dminLocal, dn[ 0 ] );
		}
	}

	z[ oz + ( ( j4 + 2 ) * strideZ ) ] = dn[ 0 ];
	z[ oz + ( ( (4 * n0) - pp ) * strideZ ) ] = emin;

	dmin[ 0 ] = dminLocal;
}


// EXPORTS //

export default dlasq5;
