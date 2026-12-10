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
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the largest absolute value of any element of a complex symmetric matrix supplied in packed storage.
*
* For a symmetric matrix, the one-norm equals the infinity-norm.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} AP - packed symmetric matrix (length >= N*(N+1)/2)
* @param {integer} strideAP - stride for AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (in complex elements)
* @param {Float64Array} WORK - workspace array (length >= N for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function zlansp( norm, uplo, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, absa, sum, re, im, pa, k, i, j;

	if ( N === 0 ) {
		return 0.0;
	}

	const Av = reinterpret( AP, 0 );
	const sap = strideAP * 2;
	const oap = offsetAP * 2;

	if ( norm === 'max' ) {
		// Find the maximum absolute value of any element
		value = 0.0;
		if ( uplo === 'upper' ) {
			// Upper packed: column j has elements (0..j) at positions k..k+j
			k = 0;
			for ( j = 0; j < N; j++ ) {
				for ( i = k; i <= k + j; i++ ) {
					pa = oap + ( i * sap );
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					sum = hypot( re, im );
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
					pa = oap + ( i * sap );
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					sum = hypot( re, im );
					if ( value < sum || sum !== sum ) {
						value = sum;
					}
				}
				k += N - j;
			}
		}
		return value;
	}

	if ( norm === 'inf-norm' || norm === 'one-norm' ) {
		// One-norm = infinity-norm for symmetric matrices
		// Accumulate column sums, exploiting symmetry
		value = 0.0;
		k = 0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				sum = 0.0;

				// Off-diagonal elements: i = 0..j-1
				for ( i = 0; i < j; i++ ) {
					pa = oap + ( k * sap );
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					absa = hypot( re, im );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
					k += 1;
				}
				// Diagonal element
				pa = oap + ( k * sap );
				re = Av[ pa ];
				im = Av[ pa + 1 ];
				WORK[ offsetWork + ( j * strideWork ) ] = sum + hypot( re, im );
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
				pa = oap + ( k * sap );
				re = Av[ pa ];
				im = Av[ pa + 1 ];
				sum = WORK[ offsetWork + ( j * strideWork ) ] + hypot( re, im );
				k += 1;

				// Off-diagonal elements: i = j+1..N-1
				for ( i = j + 1; i < N; i++ ) {
					pa = oap + ( k * sap );
					re = Av[ pa ];
					im = Av[ pa + 1 ];
					absa = hypot( re, im );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
					k += 1;
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		}
		return value;
	}

	if ( norm === 'frobenius' ) {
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
				zlassq( j, AP, strideAP, offsetAP + ( k * strideAP ), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += j + 1;
			}
		} else {
			// Lower packed: for column j (j=0..N-2), the off-diagonal elements start at position k
			k = 1;
			for ( j = 0; j < N - 1; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( N - j - 1, AP, strideAP, offsetAP + ( k * strideAP ), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += N - j;
			}
		}
		// Off-diagonal elements counted once; multiply by 2 for full matrix
		sum *= 2.0;

		// Add diagonal elements individually (real and imaginary parts separately)
		k = 0;
		for ( i = 0; i < N; i++ ) {
			pa = oap + ( k * sap );
			re = Av[ pa ];
			im = Av[ pa + 1 ];
			if ( re !== 0.0 ) {
				absa = Math.abs( re );
				if ( scale < absa ) {
					sum = 1.0 + ( sum * ( ( scale / absa ) * ( scale / absa ) ) );
					scale = absa;
				} else {
					sum += ( absa / scale ) * ( absa / scale );
				}
			}
			if ( im !== 0.0 ) {
				absa = Math.abs( im );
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
		return scale * Math.sqrt( sum );
	}

	return 0.0;
}


// EXPORTS //

export default zlansp;
