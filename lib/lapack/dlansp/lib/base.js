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
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the largest absolute value of any element of a real symmetric matrix supplied in packed storage.
*
* For a symmetric matrix, the one-norm equals the infinity-norm.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} AP - packed symmetric matrix (length >= N*(N+1)/2)
* @param {integer} strideAP - stride for AP
* @param {NonNegativeInteger} offsetAP - starting index for AP
* @param {Float64Array} WORK - workspace array (length >= N for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function dlansp( norm, uplo, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, absa, sum, k, i, j;

	if ( N === 0 ) {
		return 0.0;
	}

	if ( norm === 'max' ) {
		// Find the maximum absolute value of any element
		value = 0.0;
		if ( uplo === 'upper' ) {
			// Upper packed: column j has elements (0..j) at positions k..k+j
			k = 0;
			for ( j = 0; j < N; j++ ) {
				for ( i = k; i <= k + j; i++ ) {
					sum = Math.abs( AP[ offsetAP + ( i * strideAP ) ] );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
				}
				k += j + 1;
			}
		} else {
			// Lower packed: column j has elements (j..N-1) at positions k..k+N-j-1
			k = 0;
			for ( j = 0; j < N; j++ ) {
				for ( i = k; i <= k + N - j - 1; i++ ) {
					sum = Math.abs( AP[ offsetAP + ( i * strideAP ) ] );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
				}
				k += N - j;
			}
		}
	} else if ( norm === 'inf-norm' || norm === 'one-norm' ) {
		// One-norm = infinity-norm for symmetric matrices
		// Accumulate column sums, exploiting symmetry
		value = 0.0;
		k = 0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				sum = 0.0;

				// Off-diagonal elements: i = 0..j-1
				for ( i = 0; i < j; i++ ) {
					absa = Math.abs( AP[ offsetAP + ( k * strideAP ) ] );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
					k += 1;
				}
				// Diagonal element
				WORK[ offsetWork + ( j * strideWork ) ] = sum + Math.abs( AP[ offsetAP + ( k * strideAP ) ] );
				k += 1;
			}
			for ( i = 0; i < N; i++ ) {
				sum = WORK[ offsetWork + ( i * strideWork ) ];
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		} else {
			// Lower triangle
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
			}
			for ( j = 0; j < N; j++ ) {
				// Diagonal element
				sum = WORK[ offsetWork + ( j * strideWork ) ] + Math.abs( AP[ offsetAP + ( k * strideAP ) ] );
				k += 1;

				// Off-diagonal elements: i = j+1..N-1
				for ( i = j + 1; i < N; i++ ) {
					absa = Math.abs( AP[ offsetAP + ( k * strideAP ) ] );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
					k += 1;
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
		k = 1; // Start at second element (first off-diagonal)
		if ( uplo === 'upper' ) {
			// Upper packed: for column j (j=1..N-1), the off-diagonal elements are the first j elements
			for ( j = 1; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				dlassq( j, AP, strideAP, offsetAP + ( k * strideAP ), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += j + 1;
			}
		} else {
			// Lower packed: for column j (j=0..N-2), the off-diagonal elements start at position k+1
			k = 1;
			for ( j = 0; j < N - 1; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				dlassq( N - j - 1, AP, strideAP, offsetAP + ( k * strideAP ), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += N - j;
			}
		}
		// Off-diagonal elements counted once; multiply by 2 for full matrix
		sum *= 2.0;

		// Add diagonal elements

		// In upper packed, diagonal element of column j is at position j*(j+1)/2 + j = j*(j+3)/2

		// In lower packed, diagonal element of column j is at position j*N - j*(j-1)/2

		// But it's simpler to walk with a stride:
		k = 0;
		for ( i = 0; i < N; i++ ) {
			if ( AP[ offsetAP + ( k * strideAP ) ] !== 0.0 ) {
				absa = Math.abs( AP[ offsetAP + ( k * strideAP ) ] );
				if ( scale < absa ) {
					sum = 1.0 + ( sum * ( ( scale / absa ) * ( scale / absa ) ) );
					scale = absa;
				} else {
					sum += ( absa / scale ) * ( absa / scale );
				}
			}
			if ( uplo === 'upper' ) {
				k += i + 2;
			} else {
				k += N - i;
			}
		}
		value = scale * Math.sqrt( sum );
	} else {
		value = 0.0;
	}

	return value;
}


// EXPORTS //

export default dlansp;
