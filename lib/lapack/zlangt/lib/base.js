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

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Computes the norm of a complex general tridiagonal matrix A.
*
* The matrix A has sub-diagonal DL, diagonal D, and super-diagonal DU.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - 'max', 'one-norm', 'inf-norm', or 'frobenius'
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} DL - sub-diagonal elements (length N-1)
* @param {integer} strideDL - stride for DL (in complex elements)
* @param {NonNegativeInteger} offsetDL - starting index for DL (in complex elements)
* @param {Complex128Array} d - diagonal elements (length N)
* @param {integer} strideD - stride for d (in complex elements)
* @param {NonNegativeInteger} offsetD - starting index for d (in complex elements)
* @param {Complex128Array} DU - super-diagonal elements (length N-1)
* @param {integer} strideDU - stride for DU (in complex elements)
* @param {NonNegativeInteger} offsetDU - starting index for DU (in complex elements)
* @returns {number} the computed norm
*/
function zlangt( norm, N, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU ) {
	const scale = SCALE;
	const sumsq = SUMSQ;
	let anorm, temp, pd, pl, pu, i;

	if ( N <= 0 ) {
		return 0.0;
	}

	// Get Float64 views and convert strides/offsets from complex elements to doubles
	const DLv = reinterpret( DL, 0 );
	const dv = reinterpret( d, 0 );
	const DUv = reinterpret( DU, 0 );
	const sdl = strideDL * 2;
	const sd = strideD * 2;
	const sdu = strideDU * 2;
	const odl = offsetDL * 2;
	const od = offsetD * 2;
	const odu = offsetDU * 2;

	if ( norm === 'max' ) {
		// Max absolute value
		pd = od + ( ( N - 1 ) * sd );
		anorm = hypot( dv[ pd ], dv[ pd + 1 ] );
		for ( i = 0; i < N - 1; i++ ) {
			pl = odl + ( i * sdl );
			temp = hypot( DLv[ pl ], DLv[ pl + 1 ] );
			if ( anorm < temp || temp !== temp ) {
				anorm = temp;
			}
			pd = od + ( i * sd );
			temp = hypot( dv[ pd ], dv[ pd + 1 ] );
			if ( anorm < temp || temp !== temp ) {
				anorm = temp;
			}
			pu = odu + ( i * sdu );
			temp = hypot( DUv[ pu ], DUv[ pu + 1 ] );
			if ( anorm < temp || temp !== temp ) {
				anorm = temp;
			}
		}
	} else if ( norm === 'one-norm' ) {
		// Maximum column sum
		if ( N === 1 ) {
			anorm = hypot( dv[ od ], dv[ od + 1 ] );
		} else {
			// First column: d[0] + dl[0]
			anorm = hypot( dv[ od ], dv[ od + 1 ] ) + hypot( DLv[ odl ], DLv[ odl + 1 ] );

			// Last column: d[N-1] + du[N-2]
			pd = od + ( ( N - 1 ) * sd );
			pu = odu + ( ( N - 2 ) * sdu );
			temp = hypot( dv[ pd ], dv[ pd + 1 ] ) + hypot( DUv[ pu ], DUv[ pu + 1 ] );
			if ( anorm < temp || temp !== temp ) {
				anorm = temp;
			}
			// Middle columns: dl[i] + d[i] + du[i-1]
			for ( i = 1; i < N - 1; i++ ) {
				pd = od + ( i * sd );
				pl = odl + ( i * sdl );
				pu = odu + ( ( i - 1 ) * sdu );
				temp = hypot( dv[ pd ], dv[ pd + 1 ] ) + hypot( DLv[ pl ], DLv[ pl + 1 ] ) + hypot( DUv[ pu ], DUv[ pu + 1 ] );
				if ( anorm < temp || temp !== temp ) {
					anorm = temp;
				}
			}
		}
	} else if ( norm === 'inf-norm' ) {
		// Maximum row sum
		if ( N === 1 ) {
			anorm = hypot( dv[ od ], dv[ od + 1 ] );
		} else {
			// First row: d[0] + du[0]
			anorm = hypot( dv[ od ], dv[ od + 1 ] ) + hypot( DUv[ odu ], DUv[ odu + 1 ] );

			// Last row: d[N-1] + dl[N-2]
			pd = od + ( ( N - 1 ) * sd );
			pl = odl + ( ( N - 2 ) * sdl );
			temp = hypot( dv[ pd ], dv[ pd + 1 ] ) + hypot( DLv[ pl ], DLv[ pl + 1 ] );
			if ( anorm < temp || temp !== temp ) {
				anorm = temp;
			}
			// Middle rows: dl[i-1] + d[i] + du[i]
			for ( i = 1; i < N - 1; i++ ) {
				pd = od + ( i * sd );
				pu = odu + ( i * sdu );
				pl = odl + ( ( i - 1 ) * sdl );
				temp = hypot( dv[ pd ], dv[ pd + 1 ] ) + hypot( DUv[ pu ], DUv[ pu + 1 ] ) + hypot( DLv[ pl ], DLv[ pl + 1 ] );
				if ( anorm < temp || temp !== temp ) {
					anorm = temp;
				}
			}
		}
	} else {
		// Frobenius norm (norm === 'frobenius'; strided.js rejects any other value): sqrt( sum of squares )
		scale[ 0 ] = 0.0;
		sumsq[ 0 ] = 1.0;
		zlassq( N, d, strideD, offsetD, scale, sumsq );
		if ( N > 1 ) {
			zlassq( N - 1, DL, strideDL, offsetDL, scale, sumsq );
			zlassq( N - 1, DU, strideDU, offsetDU, scale, sumsq );
		}
		anorm = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
	}

	return anorm;
}


// EXPORTS //

export default zlangt;
