/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-lines-per-function, max-statements */

// MODULES //

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// FUNCTIONS //

/**
* Returns the larger of two values, propagating NaN.
*
* @private
* @param {number} value - current max
* @param {number} sum - candidate value
* @returns {number} larger value (NaN if sum is NaN)
*/
function maxNaN( value, sum ) {
	if ( value < sum || sum !== sum ) {
		return sum;
	}
	return value;
}


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Returns the norm of a complex triangular band matrix.
*
* The band matrix AB is stored in band format with dimensions (K+1) x N
* (complex elements). For upper triangular (UPLO='upper'), the diagonal
* is at band row K (0-indexed). For lower triangular (UPLO='lower'), the
* diagonal is at band row 0 (0-indexed).
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - norm type: `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} K - number of super/sub-diagonals
* @param {Complex128Array} AB - band matrix in band storage
* @param {integer} strideAB1 - first dimension stride (band rows, in complex elements)
* @param {integer} strideAB2 - second dimension stride (columns, in complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for AB (in complex elements)
* @param {Float64Array} WORK - workspace (length >= N for `'inf-norm'`, real)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function zlantb( norm, uplo, diag, N, K, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, temp, sum, ai, wi, i, j, l;

	if ( N === 0 ) {
		return 0.0;
	}

	// Get Float64 view and convert strides/offset from complex elements to doubles
	const ABv = reinterpret( AB, 0 );
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const oAB = offsetAB * 2;

	const udiag = ( diag === 'unit' );
	const kp1 = K + 1;

	if ( norm === 'max' ) {
		// Find max(abs(A(i,j)))
		if ( udiag ) {
			value = 1.0;
			if ( uplo === 'upper' ) {
				// Fortran: DO J=1,N; DO I=MAX(K+2-J,1),K
				// Band rows MAX(K+2-J,1) to K (1-indexed), skip diagonal at K+1
				for ( j = 0; j < N; j++ ) {
					for ( i = ( ( K + 1 - j > 1 ) ? K + 1 - j : 1 ) - 1; i < K; i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
						value = maxNaN( value, temp );
					}
				}
			} else {
				// Lower: band rows 2 to min(N+1-J,K+1) (1-indexed), skip diagonal at 1
				for ( j = 0; j < N; j++ ) {
					for ( i = 1; i < ( ( N - j < kp1 ) ? N - j : kp1 ); i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
						value = maxNaN( value, temp );
					}
				}
			}
		} else {
			value = 0.0;
			if ( uplo === 'upper' ) {
				// Fortran: DO J=1,N; DO I=MAX(K+2-J,1),K+1
				// Band rows MAX(K+2-J,1) to K+1 (1-indexed), includes diagonal
				for ( j = 0; j < N; j++ ) {
					for ( i = ( ( K + 1 - j > 1 ) ? K + 1 - j : 1 ) - 1; i < kp1; i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
						value = maxNaN( value, temp );
					}
				}
			} else {
				// Lower: band rows 1 to min(N+1-J,K+1) (1-indexed)
				for ( j = 0; j < N; j++ ) {
					for ( i = 0; i < ( ( N - j < kp1 ) ? N - j : kp1 ); i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
						value = maxNaN( value, temp );
					}
				}
			}
		}
	} else if ( norm === 'one-norm' ) {
		// One-norm: maximum column sum of abs values
		value = 0.0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				if ( udiag ) {
					sum = 1.0;

					// Band rows MAX(K+2-J,1) to K (1-indexed), skip diagonal
					for ( i = ( ( K + 1 - j > 1 ) ? K + 1 - j : 1 ) - 1; i < K; i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						sum += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				} else {
					sum = 0.0;

					// Band rows MAX(K+2-J,1) to K+1 (1-indexed), includes diagonal
					for ( i = ( ( K + 1 - j > 1 ) ? K + 1 - j : 1 ) - 1; i < kp1; i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						sum += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				}
				value = maxNaN( value, sum );
			}
		} else {
			// Lower
			for ( j = 0; j < N; j++ ) {
				if ( udiag ) {
					sum = 1.0;

					// Band rows 2 to min(N+1-J,K+1) (1-indexed)
					for ( i = 1; i < ( ( N - j < kp1 ) ? N - j : kp1 ); i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						sum += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				} else {
					sum = 0.0;

					// Band rows 1 to min(N+1-J,K+1) (1-indexed)
					for ( i = 0; i < ( ( N - j < kp1 ) ? N - j : kp1 ); i++ ) {
						ai = oAB + ( i * sa1 ) + ( j * sa2 );
						sum += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				}
				value = maxNaN( value, sum );
			}
		}
	} else if ( norm === 'inf-norm' ) {
		// Infinity-norm: maximum row sum of abs values
		// Initialize WORK array
		if ( uplo === 'upper' ) {
			if ( udiag ) {
				for ( i = 0; i < N; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 1.0;
				}
				// Fortran: DO J=1,N; L=K+1-J; DO I=MAX(1,J-K),J-1
				// For each column j, accumulate off-diagonal elements into row sums
				for ( j = 0; j < N; j++ ) {
					l = K - j; // L = K+1-J in 1-indexed = K-j in 0-indexed offset
					for ( i = ( ( j - K > 0 ) ? j - K : 0 ); i < j; i++ ) {
						// Band row index (0-indexed): l + i = K - j + i
						ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				}
			} else {
				for ( i = 0; i < N; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
				}
				// Fortran: DO J=1,N; L=K+1-J; DO I=MAX(1,J-K),J
				for ( j = 0; j < N; j++ ) {
					l = K - j;
					for ( i = ( ( j - K > 0 ) ? j - K : 0 ); i <= j; i++ ) {
						ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( ABv[ ai ], ABv[ ai + 1 ] );
					}
				}
			}
		} else if ( udiag ) {
			// Lower, unit diagonal
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + ( i * strideWork ) ] = 1.0;
			}

			// Fortran: DO J=1,N; L=1-J; DO I=J+1,MIN(N,J+K)
			for ( j = 0; j < N; j++ ) {
				l = -j; // L = 1-J in 1-indexed = -j in 0-indexed
				for ( i = j + 1; i < ( ( N < j + kp1 ) ? N : j + kp1 ); i++ ) {
					ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
					wi = offsetWork + ( i * strideWork );
					WORK[ wi ] += hypot( ABv[ ai ], ABv[ ai + 1 ] );
				}
			}
		} else {
			// Lower, non-unit diagonal
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
			}

			// Fortran: DO J=1,N; L=1-J; DO I=J,MIN(N,J+K)
			for ( j = 0; j < N; j++ ) {
				l = -j;
				for ( i = j; i < ( ( N < j + kp1 ) ? N : j + kp1 ); i++ ) {
					ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
					wi = offsetWork + ( i * strideWork );
					WORK[ wi ] += hypot( ABv[ ai ], ABv[ ai + 1 ] );
				}
			}
		}
		value = 0.0;
		for ( i = 0; i < N; i++ ) {
			temp = WORK[ offsetWork + ( i * strideWork ) ];
			value = maxNaN( value, temp );
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm using zlassq
		if ( uplo === 'upper' ) {
			if ( udiag ) {
				scale = 1.0;
				sum = N;
				if ( K > 0 ) {
					// Fortran: DO J=2,N; CALL ZLASSQ(MIN(J-1,K), AB(MAX(K+2-J,1),J), 1, ...)
					for ( j = 1; j < N; j++ ) {
						// Number of off-diagonal elements in column j above diagonal
						scaleOut[ 0 ] = scale;
						sumsq[ 0 ] = sum;
						zlassq( ( j < K ) ? j : K, AB, strideAB1, offsetAB + ( ( ( K - j > 0 ) ? K - j : 0 ) * strideAB1 ) + ( j * strideAB2 ), scaleOut, sumsq );
						scale = scaleOut[ 0 ];
						sum = sumsq[ 0 ];
					}
				}
			} else {
				scale = 0.0;
				sum = 1.0;

				// Fortran: DO J=1,N; CALL ZLASSQ(MIN(J,K+1), AB(MAX(K+2-J,1),J), 1, ...)
				for ( j = 0; j < N; j++ ) {
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( ( j + 1 < kp1 ) ? j + 1 : kp1, AB, strideAB1, offsetAB + ( ( ( K - j > 0 ) ? K - j : 0 ) * strideAB1 ) + ( j * strideAB2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
			}
		} else if ( udiag ) {
			// Lower, unit diagonal
			scale = 1.0;
			sum = N;
			if ( K > 0 ) {
				// Fortran: DO J=1,N-1; CALL ZLASSQ(MIN(N-J,K), AB(2,J), 1, ...)
				for ( j = 0; j < N - 1; j++ ) {
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( ( N - j - 1 < K ) ? N - j - 1 : K, AB, strideAB1, offsetAB + strideAB1 + ( j * strideAB2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
			}
		} else {
			// Lower, non-unit diagonal
			scale = 0.0;
			sum = 1.0;

			// Fortran: DO J=1,N; CALL ZLASSQ(MIN(N-J+1,K+1), AB(1,J), 1, ...)
			for ( j = 0; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( ( N - j < kp1 ) ? N - j : kp1, AB, strideAB1, offsetAB + ( j * strideAB2 ), scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
			}
		}
		value = scale * Math.sqrt( sum );
	} else {
		return 0.0;
	}

	return value;
}


// EXPORTS //

export default zlantb;
