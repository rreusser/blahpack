/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the
* largest absolute value of any element of a complex symmetric matrix A.
*
* NOTE: This is for SYMMETRIC matrices (not Hermitian).
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - the matrix
* @param {integer} strideA1 - first stride of A (complex elements)
* @param {integer} strideA2 - second stride of A (complex elements)
* @param {NonNegativeInteger} offsetA - offset into A (complex elements)
* @param {Float64Array} WORK - workspace of length N (only for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {number} the norm value
*/
function zlansy( norm, uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, absa, sum, pa, re, im, wk, i, j;

	if ( N === 0 ) {
		return 0.0;
	}

	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	if ( norm === 'max' ) {
		value = 0.0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i <= j; i++ ) {
					pa = oA + (i * sa1) + (j * sa2);
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					sum = hypot( re, im );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				for ( i = j; i < N; i++ ) {
					pa = oA + (i * sa1) + (j * sa2);
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					sum = hypot( re, im );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
				}
			}
		}
		return value;
	}

	if ( norm === 'one-norm' || norm === 'inf-norm' ) {
		value = 0.0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				sum = 0.0;
				for ( i = 0; i < j; i++ ) {
					pa = oA + (i * sa1) + (j * sa2);
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					absa = hypot( re, im );
					sum += absa;
					wk = offsetWork + (i * strideWork);
					WORK[ wk ] += absa;
				}
				pa = oA + (j * sa1) + (j * sa2);
				re = Av[ pa ];
				im = Av[ pa + 1 ];
				wk = offsetWork + (j * strideWork);
				WORK[ wk ] = sum + hypot( re, im );
			}
			for ( i = 0; i < N; i++ ) {
				sum = WORK[ offsetWork + (i * strideWork) ];
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		} else {
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + (i * strideWork) ] = 0.0;
			}
			for ( j = 0; j < N; j++ ) {
				pa = oA + (j * sa1) + (j * sa2);
				re = Av[ pa ];
				im = Av[ pa + 1 ];
				sum = WORK[ offsetWork + (j * strideWork) ] + hypot( re, im );
				for ( i = j + 1; i < N; i++ ) {
					pa = oA + (i * sa1) + (j * sa2);
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					absa = hypot( re, im );
					sum += absa;
					WORK[ offsetWork + (i * strideWork) ] += absa;
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		}
		return value;
	}

	if ( norm === 'frobenius' ) {
		scale = 0.0;
		sum = 1.0;
		if ( uplo === 'upper' ) {
			for ( j = 1; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( j, A, strideA1, offsetA + (j * strideA2), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
			}
		} else {
			for ( j = 0; j < N - 1; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( N - j - 1, A, strideA1, offsetA + (( j + 1 ) * strideA1) + (j * strideA2), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
			}
		}
		sum *= 2.0;
		scaleOut[ 0 ] = scale;
		sumsq[ 0 ] = sum;
		zlassq( N, A, strideA1 + strideA2, offsetA, scaleOut, sumsq );
		scale = scaleOut[ 0 ];
		sum = sumsq[ 0 ];
		return scale * Math.sqrt( sum );
	}

	return 0.0;
}


// EXPORTS //

export default zlansy;
