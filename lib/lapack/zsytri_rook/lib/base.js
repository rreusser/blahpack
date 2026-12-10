/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements, max-lines-per-function, max-len, max-lines, max-params */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import { zdotuAssign } from '../../../blas/zdotu/lib/base.js';
import zsymv from '../../zsymv/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

// the reference's -CONE: negating (1, 0) gives (-1, -0)
const NCONE = new Complex128( -1.0, -0.0 );
const CZERO = new Complex128( 0.0, 0.0 );

// Scratch for complex quotients the reference keeps in a scalar:
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Computes the inverse of a complex symmetric matrix using the factorization `A = U*D*U**T` or `A = L*D*L**T` computed by `zsytrf_rook` (rook pivoting).
*
* ## Notes
*
* -   `IPIV` is 0-based. Negative values encode 2x2 pivot blocks via bitwise NOT (`~p`). For rook pivoting, both entries of a 2x2 block are encoded independently.
* -   `A` is a `Complex128Array` representing an N-by-N matrix in 2D storage.
* -   `WORK` is a `Complex128Array` of length `N`.
* -   Returns `info`: 0 = success, k > 0 = `D(k,k)` is zero (1-based).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - symmetric matrix (overwritten with inverse)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from `zsytrf_rook` (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Complex128Array} WORK - workspace array of length `N`
* @param {integer} strideWork - stride length for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @returns {integer} status code (0 = success)
*/
function zsytriRook( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) {
	let akkp1R, akkp1I, kstep, tempR, tempI, akp1R, akp1I, dotuR, dotuI, info, akR, akI;
	let tR, tI, dR, dI, ip, kp, p, q, k;

	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	// Check that the diagonal of D is non-zero (singularity check)...
	if ( uplo === 'upper' ) {
		for ( info = N; info >= 1; info -= 1 ) {
			ip = IPIV[ offsetIPIV + ( ( info - 1 ) * strideIPIV ) ];
			p = oA + ( ( info - 1 ) * sa1 ) + ( ( info - 1 ) * sa2 );
			if ( ip >= 0 && Av[ p ] === 0.0 && Av[ p + 1 ] === 0.0 ) {
				return info;
			}
		}
	} else {
		for ( info = 1; info <= N; info += 1 ) {
			ip = IPIV[ offsetIPIV + ( ( info - 1 ) * strideIPIV ) ];
			p = oA + ( ( info - 1 ) * sa1 ) + ( ( info - 1 ) * sa2 );
			if ( ip >= 0 && Av[ p ] === 0.0 && Av[ p + 1 ] === 0.0 ) {
				return info;
			}
		}
	}
	info = 0;

	if ( uplo === 'upper' ) {
		// Compute inv(A) from the factorization A = U*D*U**T
		k = 1;

		while ( k <= N ) {
			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block: A(k,k) = ONE / A(k,k) (complex division)
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( Av, p, 1.0, 0.0, Av[ p ], Av[ p + 1 ] );

				if ( k > 1 ) {
					zcopy( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ) );
					zdotuAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ p ] -= dotuR;
					Av[ p + 1 ] -= dotuI;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block: T = A(k, k+1)
				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				tR = Av[ q ];
				tI = Av[ q + 1 ];

				// AK = A(k,k) / T
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p ], Av[ p + 1 ], tR, tI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// AKP1 = A(k+1,k+1) / T
				q = oA + ( k * sa1 ) + ( k * sa2 );
				cmplx.divTo( CDIV, 0, Av[ q ], Av[ q + 1 ], tR, tI );
				akp1R = CDIV[ 0 ];
				akp1I = CDIV[ 1 ];

				// AKKP1 = A(k,k+1) / T
				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				cmplx.divTo( CDIV, 0, Av[ q ], Av[ q + 1 ], tR, tI );
				akkp1R = CDIV[ 0 ];
				akkp1I = CDIV[ 1 ];

				// D = T * (AK*AKP1 - ONE)
				tempR = ( akR * akp1R ) - ( akI * akp1I );
				tempI = ( akR * akp1I ) + ( akI * akp1R );
				tempR -= 1.0;
				dR = ( tR * tempR ) - ( tI * tempI );
				dI = ( tR * tempI ) + ( tI * tempR );

				// A(k,k) = AKP1 / D
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( Av, p, akp1R, akp1I, dR, dI );

				// A(k+1,k+1) = AK / D
				q = oA + ( k * sa1 ) + ( k * sa2 );
				cmplx.divTo( Av, q, akR, akI, dR, dI );

				// A(k,k+1) = -AKKP1 / D
				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				cmplx.divTo( Av, q, akkp1R, akkp1I, dR, dI );
				Av[ q ] = -Av[ q ];
				Av[ q + 1 ] = -Av[ q + 1 ];

				if ( k > 1 ) {
					// Process column k
					zcopy( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					zdotuAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ p ] -= dotuR;
					Av[ p + 1 ] -= dotuI;

					zdotuAssign( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( k * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
					Av[ q ] -= dotuR;
					Av[ q + 1 ] -= dotuI;

					// Process column k+1
					zcopy( k - 1, A, strideA1, offsetA + ( k * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA2 ) );

					q = oA + ( k * sa1 ) + ( k * sa2 );
					zdotuAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ q ] -= dotuR;
					Av[ q + 1 ] -= dotuI;
				}
				kstep = 2;
			}

			if ( kstep === 1 ) {
				// Interchange rows and columns K and IPIV(K) in the leading submatrix
				kp = ip + 1;
				if ( kp !== k ) {
					if ( kp > 1 ) {
						zswap( kp - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( k - kp - 1, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( kp * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}
			} else {
				// 2x2 pivot: swap K with -IPIV(K), then K+1 with -IPIV(K+1)
				kp = ( ~ip ) + 1;
				if ( kp !== k ) {
					if ( kp > 1 ) {
						zswap( kp - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( k - kp - 1, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( kp * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;

					// Swap A(k, k+1) <-> A(kp, k+1)
					p = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( k * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}

				k += 1;
				ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
				kp = ( ~ip ) + 1;
				if ( kp !== k ) {
					if ( kp > 1 ) {
						zswap( kp - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( k - kp - 1, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( kp * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}
			}

			k += 1;
		}
	} else {
		// Lower triangle: compute inv(A) from A = L*D*L**T
		k = N;

		while ( k >= 1 ) {
			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( Av, p, 1.0, 0.0, Av[ p ], Av[ p + 1 ] );

				if ( k < N ) {
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ) );
					zdotuAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ p ] -= dotuR;
					Av[ p + 1 ] -= dotuI;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block: T = A(k, k-1)
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				tR = Av[ q ];
				tI = Av[ q + 1 ];

				// AK = A(k-1, k-1) / T
				p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p ], Av[ p + 1 ], tR, tI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// AKP1 = A(k, k) / T
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ q ], Av[ q + 1 ], tR, tI );
				akp1R = CDIV[ 0 ];
				akp1I = CDIV[ 1 ];

				// AKKP1 = A(k, k-1) / T
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ q ], Av[ q + 1 ], tR, tI );
				akkp1R = CDIV[ 0 ];
				akkp1I = CDIV[ 1 ];

				// D = T * (AK*AKP1 - ONE)
				tempR = ( akR * akp1R ) - ( akI * akp1I );
				tempI = ( akR * akp1I ) + ( akI * akp1R );
				tempR -= 1.0;
				dR = ( tR * tempR ) - ( tI * tempI );
				dI = ( tR * tempI ) + ( tI * tempR );

				// A(k-1,k-1) = AKP1 / D
				p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				cmplx.divTo( Av, p, akp1R, akp1I, dR, dI );

				// A(k,k) = AK / D
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				cmplx.divTo( Av, q, akR, akI, dR, dI );

				// A(k,k-1) = -AKKP1 / D
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				cmplx.divTo( Av, q, akkp1R, akkp1I, dR, dI );
				Av[ q ] = -Av[ q ];
				Av[ q + 1 ] = -Av[ q + 1 ];

				if ( k < N ) {
					// Process column k
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ) );

					q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					zdotuAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ q ] -= dotuR;
					Av[ q + 1 ] -= dotuI;

					zdotuAssign( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					Av[ q ] -= dotuR;
					Av[ q + 1 ] -= dotuI;

					// Process column k-1
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), WORK, strideWork, offsetWork );
					zsymv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ) );

					p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					zdotuAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					Av[ p ] -= dotuR;
					Av[ p + 1 ] -= dotuI;
				}
				kstep = 2;
			}

			if ( kstep === 1 ) {
				kp = ip + 1;
				if ( kp !== k ) {
					if ( kp < N ) {
						zswap( N - kp, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( kp * strideA1 ) + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( kp - k - 1, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( k * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}
			} else {
				// 2x2 pivot: swap K with -IPIV(K), then K-1 with -IPIV(K-1)
				kp = ( ~ip ) + 1;
				if ( kp !== k ) {
					if ( kp < N ) {
						zswap( N - kp, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( kp * strideA1 ) + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( kp - k - 1, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( k * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;

					// Swap A(k, k-1) <-> A(kp, k-1)
					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}

				k -= 1;
				ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
				kp = ( ~ip ) + 1;
				if ( kp !== k ) {
					if ( kp < N ) {
						zswap( N - kp, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( kp * strideA1 ) + ( ( kp - 1 ) * strideA2 ) );
					}
					zswap( kp - k - 1, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA2, offsetA + ( ( kp - 1 ) * strideA1 ) + ( k * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = Av[ p + 1 ];
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = Av[ q + 1 ];
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}
			}

			k -= 1;
		}
	}

	return info;
}


// EXPORTS //

export default zsytriRook;
