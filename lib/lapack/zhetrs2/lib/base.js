/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function */

// MODULES //

import { reinterpret } from '../../../util.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import zsyconv from '../../zsyconv/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

const CONE = new Complex128( 1.0, 0.0 );

// Workspace for the quotient of one complex division (`cmplx.divTo`).
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Solves A·X = B with a complex Hermitian matrix A using the factorization.
* A = U·D·Uᴴ or A = L·D·Lᴴ computed by ZHETRF.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @param {Complex128Array} A - factored matrix from zhetrf
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Int32Array} IPIV - pivot indices from zhetrf (0-based)
* @param {integer} strideIPIV - stride of IPIV
* @param {NonNegativeInteger} offsetIPIV - offset into IPIV
* @param {Complex128Array} B - right hand side / solution matrix
* @param {integer} strideB1 - first stride of B
* @param {integer} strideB2 - second stride of B
* @param {NonNegativeInteger} offsetB - offset into B
* @param {Complex128Array} WORK - workspace, length N
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {integer} info - 0 if successful
*/
function zhetrs2( uplo, N, nrhs, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork ) {
	let akm1kR, akm1kI, denomR, denomI, akm1R, akm1I, akR, akI, bkm1R, bkm1I;
	let bkR, bkI, kp, s, i, j, k, p1, p2;

	if ( N === 0 || nrhs === 0 ) {
		return 0;
	}

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Wv = reinterpret( WORK, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sw = strideWork * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oW = offsetWork * 2;

	// Convert: extract off-diagonal of D into WORK, apply permutations
	zsyconv( uplo, 'convert', N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork );

	if ( uplo === 'upper' ) {
		// Apply row permutations: backward
		k = N - 1;
		while ( k >= 0 ) {
			if ( IPIV[ offsetIPIV + (k * strideIPIV) ] >= 0 ) {
				kp = IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( kp !== k ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k -= 1;
			} else {
				kp = ~IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( kp === ( ~IPIV[ offsetIPIV + (( k - 1 ) * strideIPIV) ] ) ) {
					zswap( nrhs, B, strideB2, offsetB + (( k - 1 ) * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k -= 2;
			}
		}

		// Solve U*X = B
		ztrsm( 'left', 'upper', 'no-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Solve D*X = B
		i = N - 1;
		while ( i >= 0 ) {
			if ( IPIV[ offsetIPIV + (i * strideIPIV) ] >= 0 ) {
				s = 1.0 / Av[ oA + (i * sa1) + (i * sa2) ];
				zdscal( nrhs, s, B, strideB2, offsetB + (i * strideB1) );
			} else if ( i > 0 ) {
				if ( ( ~IPIV[ offsetIPIV + (( i - 1 ) * strideIPIV) ] ) === ( ~IPIV[ offsetIPIV + (i * strideIPIV) ] ) ) {
					akm1kR = Wv[ oW + (i * sw) ];
					akm1kI = Wv[ oW + (i * sw) + 1 ];

					cmplx.divTo( CDIV, 0, Av[ oA + (( i - 1 ) * sa1) + (( i - 1 ) * sa2) ], Av[ oA + (( i - 1 ) * sa1) + (( i - 1 ) * sa2) + 1 ], akm1kR, akm1kI );
					akm1R = CDIV[ 0 ];
					akm1I = CDIV[ 1 ];

					cmplx.divTo( CDIV, 0, Av[ oA + (i * sa1) + (i * sa2) ], Av[ oA + (i * sa1) + (i * sa2) + 1 ], akm1kR, -akm1kI );
					akR = CDIV[ 0 ];
					akI = CDIV[ 1 ];

					denomR = (akm1R * akR) - (akm1I * akI) - 1.0;
					denomI = (akm1R * akI) + (akm1I * akR);

					for ( j = 0; j < nrhs; j++ ) {
						p1 = oB + (( i - 1 ) * sb1) + (j * sb2);
						p2 = oB + (i * sb1) + (j * sb2);

						cmplx.divTo( CDIV, 0, Bv[ p1 ], Bv[ p1 + 1 ], akm1kR, akm1kI );
						bkm1R = CDIV[ 0 ];
						bkm1I = CDIV[ 1 ];

						cmplx.divTo( CDIV, 0, Bv[ p2 ], Bv[ p2 + 1 ], akm1kR, -akm1kI );
						bkR = CDIV[ 0 ];
						bkI = CDIV[ 1 ];

						cmplx.divTo( Bv, p1, (akR * bkm1R) - (akI * bkm1I) - bkR, (akR * bkm1I) + (akI * bkm1R) - bkI, denomR, denomI );

						cmplx.divTo( Bv, p2, (akm1R * bkR) - (akm1I * bkI) - bkm1R, (akm1R * bkI) + (akm1I * bkR) - bkm1I, denomR, denomI );
					}
					i -= 1;
				}
			}
			i -= 1;
		}

		// Solve U^H * X = B
		ztrsm( 'left', 'upper', 'conjugate-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Reverse permutations: forward
		k = 0;
		while ( k < N ) {
			if ( IPIV[ offsetIPIV + (k * strideIPIV) ] >= 0 ) {
				kp = IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( kp !== k ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k += 1;
			} else {
				kp = ~IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( k < N - 1 && kp === ( ~IPIV[ offsetIPIV + (( k + 1 ) * strideIPIV) ] ) ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k += 2;
			}
		}
	} else {
		// Lower

		// Forward permutations
		k = 0;
		while ( k < N ) {
			if ( IPIV[ offsetIPIV + (k * strideIPIV) ] >= 0 ) {
				kp = IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( kp !== k ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k += 1;
			} else {
				kp = ~IPIV[ offsetIPIV + (( k + 1 ) * strideIPIV) ];
				if ( kp === ( ~IPIV[ offsetIPIV + (k * strideIPIV) ] ) ) {
					zswap( nrhs, B, strideB2, offsetB + (( k + 1 ) * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k += 2;
			}
		}

		// Solve L*X = B
		ztrsm( 'left', 'lower', 'no-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Solve D*X = B
		i = 0;
		while ( i < N ) {
			if ( IPIV[ offsetIPIV + (i * strideIPIV) ] >= 0 ) {
				s = 1.0 / Av[ oA + (i * sa1) + (i * sa2) ];
				zdscal( nrhs, s, B, strideB2, offsetB + (i * strideB1) );
			} else {
				akm1kR = Wv[ oW + (i * sw) ];
				akm1kI = Wv[ oW + (i * sw) + 1 ];

				cmplx.divTo( CDIV, 0, Av[ oA + (i * sa1) + (i * sa2) ], Av[ oA + (i * sa1) + (i * sa2) + 1 ], akm1kR, -akm1kI );
				akm1R = CDIV[ 0 ];
				akm1I = CDIV[ 1 ];

				cmplx.divTo( CDIV, 0, Av[ oA + (( i + 1 ) * sa1) + (( i + 1 ) * sa2) ], Av[ oA + (( i + 1 ) * sa1) + (( i + 1 ) * sa2) + 1 ], akm1kR, akm1kI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				denomR = (akm1R * akR) - (akm1I * akI) - 1.0;
				denomI = (akm1R * akI) + (akm1I * akR);

				for ( j = 0; j < nrhs; j++ ) {
					p1 = oB + (i * sb1) + (j * sb2);
					p2 = oB + (( i + 1 ) * sb1) + (j * sb2);

					cmplx.divTo( CDIV, 0, Bv[ p1 ], Bv[ p1 + 1 ], akm1kR, -akm1kI );
					bkm1R = CDIV[ 0 ];
					bkm1I = CDIV[ 1 ];

					cmplx.divTo( CDIV, 0, Bv[ p2 ], Bv[ p2 + 1 ], akm1kR, akm1kI );
					bkR = CDIV[ 0 ];
					bkI = CDIV[ 1 ];

					cmplx.divTo( Bv, p1, (akR * bkm1R) - (akI * bkm1I) - bkR, (akR * bkm1I) + (akI * bkm1R) - bkI, denomR, denomI );

					cmplx.divTo( Bv, p2, (akm1R * bkR) - (akm1I * bkI) - bkm1R, (akm1R * bkI) + (akm1I * bkR) - bkm1I, denomR, denomI );
				}
				i += 1;
			}
			i += 1;
		}

		// Solve L^H * X = B
		ztrsm( 'left', 'lower', 'conjugate-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Reverse permutations: backward
		k = N - 1;
		while ( k >= 0 ) {
			if ( IPIV[ offsetIPIV + (k * strideIPIV) ] >= 0 ) {
				kp = IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( kp !== k ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k -= 1;
			} else {
				kp = ~IPIV[ offsetIPIV + (k * strideIPIV) ];
				if ( k > 0 && kp === ( ~IPIV[ offsetIPIV + (( k - 1 ) * strideIPIV) ] ) ) {
					zswap( nrhs, B, strideB2, offsetB + (k * strideB1), B, strideB2, offsetB + (kp * strideB1) );
				}
				k -= 2;
			}
		}
	}

	// Revert zsyconv
	zsyconv( uplo, 'revert', N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork );

	return 0;
}


// EXPORTS //

export default zhetrs2;
