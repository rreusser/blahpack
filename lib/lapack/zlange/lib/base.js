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
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Computes the value of a matrix norm for a complex matrix.
*
* Supports norms: `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {Complex128Array} A - complex matrix
* @param {integer} strideA1 - first dimension stride (in complex elements)
* @param {integer} strideA2 - second dimension stride (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Float64Array} WORK - workspace (length >= M for `'inf-norm'`, real)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function zlange( norm, M, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, temp, sum, ai, wi, i, j;

	if ( M === 0 || N === 0 ) {
		return 0.0;
	}

	// Get Float64 view and convert strides/offset
	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	if ( norm === 'max' ) {
		// Max absolute value
		value = 0.0;
		for ( j = 0; j < N; j++ ) {
			ai = oA + (j * sa2);
			for ( i = 0; i < M; i++ ) {
				temp = hypot( Av[ ai ], Av[ ai + 1 ] );
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
				ai += sa1;
			}
		}
	} else if ( norm === 'one-norm' ) {
		// One-norm: maximum column sum of abs values
		value = 0.0;
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			ai = oA + (j * sa2);
			for ( i = 0; i < M; i++ ) {
				sum += hypot( Av[ ai ], Av[ ai + 1 ] );
				ai += sa1;
			}
			if ( value < sum || sum !== sum ) {
				value = sum;
			}
		}
	} else if ( norm === 'inf-norm' ) {
		// Infinity-norm: maximum row sum of abs values
		for ( i = 0; i < M; i++ ) {
			wi = offsetWork + (i * strideWork);
			WORK[ wi ] = 0.0;
		}
		for ( j = 0; j < N; j++ ) {
			ai = oA + (j * sa2);
			wi = offsetWork;
			for ( i = 0; i < M; i++ ) {
				WORK[ wi ] += hypot( Av[ ai ], Av[ ai + 1 ] );
				ai += sa1;
				wi += strideWork;
			}
		}
		value = 0.0;
		for ( i = 0; i < M; i++ ) {
			wi = offsetWork + (i * strideWork);
			temp = WORK[ wi ];
			if ( value < temp || temp !== temp ) {
				value = temp;
			}
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm: scale * sqrt(sumsq) using zlassq per column
		// Zlassq now takes Complex128Array with offset in complex elements
		scale = 0.0;
		sum = 1.0;
		for ( j = 0; j < N; j++ ) {
			scaleOut[ 0 ] = scale;
			sumsq[ 0 ] = sum;
			zlassq( M, A, strideA1, offsetA + (j * strideA2), scaleOut, sumsq );
			scale = scaleOut[ 0 ];
			sum = sumsq[ 0 ];
		}
		value = scale * Math.sqrt( sum );
	} else {
		value = 0.0;
	}

	return value;
}


// EXPORTS //

export default zlange;
