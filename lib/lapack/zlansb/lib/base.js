/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-lines-per-function, max-statements */

// MODULES //

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// FUNCTIONS //

/**
* Returns the minimum of two values.
*
* @private
* @param {number} a - first value
* @param {number} b - second value
* @returns {number} minimum
*/
function min( a, b ) {
	return ( a < b ) ? a : b;
}

/**
* Returns the maximum of two values.
*
* @private
* @param {number} a - first value
* @param {number} b - second value
* @returns {number} maximum
*/
function max( a, b ) {
	return ( a > b ) ? a : b;
}


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Returns the value of the one norm, Frobenius norm, infinity norm, or largest absolute value of a complex symmetric band matrix.
*
* ## Notes
*
* Band storage: the matrix A is stored in band format in AB with (K+1) rows
* and N columns (complex elements). For upper triangular:
* `AB(k+1+i-j, j) = A(i,j)` for `max(1,j-k) <= i <= j` (Fortran 1-indexed).
* For lower triangular:
* `AB(1+i-j, j) = A(i,j)` for `j <= i <= min(n, j+k)` (Fortran 1-indexed).
*
* All elements (including the diagonal) are fully complex. This differs from
* the Hermitian variant (zlanhb) where the diagonal is real.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - norm type: 'max' (max abs), 'one-norm' (one-norm), 'inf-norm' (infinity-norm), 'frobenius' (Frobenius)
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangular part is stored: 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} K - number of super-diagonals (upper) or sub-diagonals (lower)
* @param {Complex128Array} AB - band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of `AB` (in complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (in complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for `AB` (in complex elements)
* @param {Float64Array} WORK - workspace array (length >= N for 'one-norm' or 'inf-norm')
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {number} norm value
*/
function zlansb( norm, uplo, N, K, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, absa, temp, sum, ai, nn, l, i, j;

	if ( N === 0 ) {
		return 0.0;
	}

	// Get Float64 view and convert strides/offset from complex elements to doubles
	const ABv = reinterpret( AB, 0 );
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const oAB = offsetAB * 2;

	if ( norm === 'max' ) {
		// Find max(abs(A(i,j)))
		// All elements are fully complex (symmetric, not Hermitian)
		value = 0.0;
		if ( uplo === 'upper' ) {
			// Fortran: DO J=1,N; DO I=MAX(K+2-J,1),K+1
			// 0-indexed: for j=0..N-1; for i=max(K-j,0)..K
			for ( j = 0; j < N; j++ ) {
				for ( i = max( K - j, 0 ); i <= K; i++ ) {
					ai = oAB + ( i * sa1 ) + ( j * sa2 );
					temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
					if ( value < temp || temp !== temp ) {
						value = temp;
					}
				}
			}
		} else {
			// Fortran: DO J=1,N; DO I=1,MIN(N+1-J,K+1)
			// 0-indexed: for j=0..N-1; for i=0..min(N-j,K+1)-1
			for ( j = 0; j < N; j++ ) {
				nn = min( N - j, K + 1 );
				for ( i = 0; i < nn; i++ ) {
					ai = oAB + ( i * sa1 ) + ( j * sa2 );
					temp = hypot( ABv[ ai ], ABv[ ai + 1 ] );
					if ( value < temp || temp !== temp ) {
						value = temp;
					}
				}
			}
		}
	} else if ( norm === 'one-norm' || norm === 'inf-norm' ) {
		// For symmetric matrices, norm1 = normI
		// All elements use complex modulus
		value = 0.0;
		if ( uplo === 'upper' ) {
			// Fortran: DO J=1,N; SUM=0; L=K+1-J; DO I=MAX(1,J-K),J-1; ABSA=|AB(L+I,J)|; SUM+=ABSA; WORK(I)+=ABSA; WORK(J)=SUM+|AB(K+1,J)|
			// 0-indexed: for j=0..N-1; l=K-j; for i=max(0,j-K)..j-1
			for ( j = 0; j < N; j++ ) {
				sum = 0.0;
				l = K - j;
				for ( i = max( 0, j - K ); i <= j - 1; i++ ) {
					ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
					absa = hypot( ABv[ ai ], ABv[ ai + 1 ] );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
				}
				ai = oAB + ( K * sa1 ) + ( j * sa2 );
				WORK[ offsetWork + ( j * strideWork ) ] = sum + hypot( ABv[ ai ], ABv[ ai + 1 ] );
			}
			for ( i = 0; i < N; i++ ) {
				temp = WORK[ offsetWork + ( i * strideWork ) ];
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
			}
		} else {
			// Lower case
			// Fortran: DO I=1,N; WORK(I)=0; DO J=1,N; SUM=WORK(J)+|AB(1,J)|; L=1-J; DO I=J+1,MIN(N,J+K)
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
			}
			for ( j = 0; j < N; j++ ) {
				ai = oAB + ( j * sa2 );
				sum = WORK[ offsetWork + ( j * strideWork ) ] + hypot( ABv[ ai ], ABv[ ai + 1 ] );
				l = -j;
				for ( i = j + 1; i <= min( N - 1, j + K ); i++ ) {
					ai = oAB + ( ( l + i ) * sa1 ) + ( j * sa2 );
					absa = hypot( ABv[ ai ], ABv[ ai + 1 ] );
					sum += absa;
					WORK[ offsetWork + ( i * strideWork ) ] += absa;
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm
		// All elements (including diagonal) are complex, so use zlassq throughout
		scale = 0.0;
		sum = 1.0;
		if ( K > 0 ) {
			if ( uplo === 'upper' ) {
				// Fortran: DO J=2,N; CALL ZLASSQ(MIN(J-1,K), AB(MAX(K+2-J,1),J), 1, SCALE, SUM)
				// 0-indexed: for j=1..N-1; count=min(j,K); startRow=max(K-j,0)
				for ( j = 1; j < N; j++ ) {
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( min( j, K ), AB, strideAB1, offsetAB + ( max( K - j, 0 ) * strideAB1 ) + ( j * strideAB2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
				l = K;
			} else {
				// Fortran: DO J=1,N-1; CALL ZLASSQ(MIN(N-J,K), AB(2,J), 1, SCALE, SUM)
				// 0-indexed: for j=0..N-2; count=min(N-j-1,K); startRow=1
				for ( j = 0; j < N - 1; j++ ) {
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( min( N - j - 1, K ), AB, strideAB1, offsetAB + strideAB1 + ( j * strideAB2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
				l = 0;
			}
			sum *= 2.0;
		} else {
			l = 0;
		}
		// Add diagonal: CALL ZLASSQ(N, AB(L,1), LDAB, SCALE, SUM)
		// Diagonal is complex, so use zlassq (not manual real accumulation)
		scaleOut[ 0 ] = scale;
		sumsq[ 0 ] = sum;
		zlassq( N, AB, strideAB2, offsetAB + ( l * strideAB1 ), scaleOut, sumsq );
		scale = scaleOut[ 0 ];
		sum = sumsq[ 0 ];
		value = scale * Math.sqrt( sum );
	} else {
		value = 0.0;
	}

	return value;
}


// EXPORTS //

export default zlansb;
