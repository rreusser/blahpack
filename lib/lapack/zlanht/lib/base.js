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
import dlassq from '../../dlassq/lib/base.js';
import zlassq from '../../zlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ_OUT = new Float64Array( 1 );


// MAIN //

/**
* Computes the norm of a complex Hermitian tridiagonal matrix A.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Float64Array} d - diagonal elements (real), length N
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - starting index for d
* @param {Complex128Array} e - off-diagonal elements (complex), length N-1
* @param {integer} strideE - stride for e (in complex elements)
* @param {NonNegativeInteger} offsetE - starting index for e (in complex elements)
* @returns {number} the computed norm value
*/
function zlanht( norm, N, d, strideD, offsetD, e, strideE, offsetE ) {
	const scale = SCALE;
	scale[ 0 ] = 0.0;
	const sumsq = SUMSQ;
	const scaleOut = SCALE_OUT;
	const sumsqOut = SUMSQ_OUT;
	let anorm = NaN, sum, id, ie, i;

	if ( N <= 0 ) {
		return 0.0;
	}

	// Get Float64 view for complex E and convert strides/offsets
	const ev = reinterpret( e, 0 );
	const se = strideE * 2;
	const oe = offsetE * 2;

	if ( norm === 'max' ) {
		// Max absolute value: max( |d[i]|, |e[i]| )
		id = offsetD + ( ( N - 1 ) * strideD );
		anorm = Math.abs( d[ id ] );
		id = offsetD;
		ie = oe;
		for ( i = 0; i < N - 1; i++ ) {
			sum = Math.abs( d[ id ] );
			if ( anorm < sum || sum !== sum ) {
				anorm = sum;
			}
			sum = hypot( ev[ ie ], ev[ ie + 1 ] );
			if ( anorm < sum || sum !== sum ) {
				anorm = sum;
			}
			id += strideD;
			ie += se;
		}
	} else if ( norm === 'one-norm' || norm === 'inf-norm' ) {
		// One norm / infinity norm (equal for Hermitian matrices)
		if ( N === 1 ) {
			anorm = Math.abs( d[ offsetD ] );
		} else {
			// First column/row: |d[0]| + |e[0]|
			anorm = Math.abs( d[ offsetD ] ) + hypot( ev[ oe ], ev[ oe + 1 ] );

			// Last column/row: |e[N-2]| + |d[N-1]|
			ie = oe + ( ( N - 2 ) * se );
			sum = hypot( ev[ ie ], ev[ ie + 1 ] ) + Math.abs( d[ offsetD + ( ( N - 1 ) * strideD ) ] );
			if ( anorm < sum || sum !== sum ) {
				anorm = sum;
			}

			// Interior columns/rows: |e[i-1]| + |d[i]| + |e[i]|
			id = offsetD + strideD;
			ie = oe;
			for ( i = 1; i < N - 1; i++ ) {
				sum = Math.abs( d[ id ] ) + hypot( ev[ ie ], ev[ ie + 1 ] ) + hypot( ev[ ie + se ], ev[ ie + se + 1 ] );
				if ( anorm < sum || sum !== sum ) {
					anorm = sum;
				}
				id += strideD;
				ie += se;
			}
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm: sqrt( sum(d[i]^2) + 2*sum(|e[i]|^2) )
		// Use zlassq for complex off-diagonal, dlassq for real diagonal

		// Start with off-diagonal (counted twice for Hermitian)
		if ( N > 1 ) {
			scale[ 0 ] = 0.0;
			sumsq[ 0 ] = 1.0;
			zlassq( N - 1, e, strideE, offsetE, scale, sumsq );
			sum = 2.0 * sumsq[ 0 ];
		} else {
			sum = 1.0;
		}

		// Add diagonal elements
		if ( N > 1 ) {
			scaleOut[ 0 ] = scale[ 0 ];
			sumsqOut[ 0 ] = sum;
			dlassq( N, d, strideD, offsetD, scaleOut, sumsqOut );
		} else {
			scaleOut[ 0 ] = 0.0;
			sumsqOut[ 0 ] = 1.0;
			dlassq( N, d, strideD, offsetD, scaleOut, sumsqOut );
		}
		anorm = scaleOut[ 0 ] * Math.sqrt( sumsqOut[ 0 ] );
	}

	return anorm;
}


// EXPORTS //

export default zlanht;
