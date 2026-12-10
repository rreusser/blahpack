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

import dlassq from '../../dlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Computes the value of the one-norm, Frobenius norm, infinity-norm, or the
* largest absolute value of any element of a real symmetric matrix.
*
* For a symmetric matrix, the one-norm equals the infinity-norm.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - real symmetric matrix
* @param {integer} strideA1 - first dimension stride for A
* @param {integer} strideA2 - second dimension stride for A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} WORK - workspace array (length >= N for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function dlansy( norm, uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, absa, sum, ai, wi, i, j;

	if ( N === 0 ) {
		return 0.0;
	}

	if ( norm === 'max' ) {
		// Max absolute value
		value = 0.0;
		if ( uplo === 'upper' ) {
			// Upper triangle: iterate j=0..N-1, i=0..j
			for ( j = 0; j < N; j++ ) {
				ai = offsetA + (j * strideA2);
				for ( i = 0; i <= j; i++ ) {
					sum = Math.abs( A[ ai ] );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
					ai += strideA1;
				}
			}
		} else {
			// Lower triangle: iterate j=0..N-1, i=j..N-1
			for ( j = 0; j < N; j++ ) {
				ai = offsetA + (j * strideA2) + (j * strideA1);
				for ( i = j; i < N; i++ ) {
					sum = Math.abs( A[ ai ] );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
					ai += strideA1;
				}
			}
		}
	} else if ( norm === 'inf-norm' || norm === 'one-norm' ) {
		// One-norm = infinity-norm for symmetric matrices
		// Compute column sums, exploiting symmetry: off-diagonal element A(i,j)
		// Contributes to both column i and column j sums.
		value = 0.0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				sum = 0.0;
				ai = offsetA + (j * strideA2);

				// Off-diagonal elements: i = 0..j-1
				for ( i = 0; i < j; i++ ) {
					absa = Math.abs( A[ ai ] );
					sum += absa;

					// Also add to row i's sum (stored in WORK[i])
					WORK[ offsetWork + (i * strideWork) ] += absa;
					ai += strideA1;
				}
				// Diagonal element
				WORK[ offsetWork + (j * strideWork) ] = sum + Math.abs( A[ ai ] );
			}
			for ( i = 0; i < N; i++ ) {
				wi = offsetWork + (i * strideWork);
				sum = WORK[ wi ];
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		} else {
			// Lower triangle
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + (i * strideWork) ] = 0.0;
			}
			for ( j = 0; j < N; j++ ) {
				// Diagonal element
				sum = WORK[ offsetWork + (j * strideWork) ] + Math.abs( A[ offsetA + (j * strideA2) + (j * strideA1) ] );
				ai = offsetA + (j * strideA2) + (( j + 1 ) * strideA1);

				// Off-diagonal elements: i = j+1..N-1
				for ( i = j + 1; i < N; i++ ) {
					absa = Math.abs( A[ ai ] );
					sum += absa;
					WORK[ offsetWork + (i * strideWork) ] += absa;
					ai += strideA1;
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm
		// Count off-diagonal elements twice (symmetry), then add diagonal
		scale = 0.0;
		sum = 1.0;
		if ( uplo === 'upper' ) {
			// Upper triangle off-diagonal: columns j=1..N-1, rows 0..j-1
			for ( j = 1; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				dlassq( j, A, strideA1, offsetA + (j * strideA2), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
			}
		} else {
			// Lower triangle off-diagonal: columns j=0..N-2, rows j+1..N-1
			for ( j = 0; j < N - 1; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				dlassq( N - j - 1, A, strideA1, offsetA + (j * strideA2) + (( j + 1 ) * strideA1), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
			}
		}
		// Off-diagonal elements counted once, but appear twice in the full matrix
		sum *= 2.0;

		// Add diagonal elements
		scaleOut[ 0 ] = scale;
		sumsq[ 0 ] = sum;
		dlassq( N, A, strideA1 + strideA2, offsetA, scaleOut, sumsq );
		scale = scaleOut[ 0 ];
		sum = sumsq[ 0 ];
		value = scale * Math.sqrt( sum );
	} else {
		value = 0.0;
	}

	return value;
}


// EXPORTS //

export default dlansy;
