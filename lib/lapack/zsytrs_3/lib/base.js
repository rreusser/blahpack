/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function */

// MODULES //

import { reinterpret } from '../../../util.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const D_INV = { 're': 0.0, 'im': 0.0 }; // dInv

const CONE = new Complex128( 1.0, 0.0 );

// Workspace for the quotient of one complex division (`cmplx.divTo`).
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Solves a system of linear equations `A*X = B` with a complex symmetric (NOT Hermitian) matrix `A` using the factorization `A = P*U*D*U^T*P^T` or `A = P*L*D*L^T*P^T` computed by `zsytrf_rk` (rook, bounded Bunch-Kaufman).
*
* The diagonal block matrix `D` has fully complex diagonal entries stored on the diagonal of `A`; complex super- (UPLO='upper') or sub- (UPLO='lower') diagonal entries that describe `2x2` pivot blocks live in `e`.
*
* IPIV uses the JS bitwise-NOT convention used by `zsytrf_rk`: positive 0-based indices for `1x1` pivot blocks, and `~kp` for `2x2` pivot blocks.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`, must match the factorization
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {NonNegativeInteger} nrhs - number of right-hand side vectors
* @param {Complex128Array} A - factored matrix from `zsytrf_rk`
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Complex128Array} e - super- or sub-diagonal entries of the block diagonal matrix `D`
* @param {integer} strideE - stride length for `e` (in complex elements)
* @param {NonNegativeInteger} offsetE - starting index for `e` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from `zsytrf_rk` (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Complex128Array} B - input/output right-hand side / solution matrix
* @param {integer} strideB1 - stride of the first dimension of `B` (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (in complex elements)
* @returns {integer} status code (0 = success)
*/
function zsytrs3( uplo, N, nrhs, A, strideA1, strideA2, offsetA, e, strideE, offsetE, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB ) {
	let akm1kR, akm1kI, denomR, denomI, akm1R, akm1I, bkm1R, bkm1I, akR;
	let akI, bkR, bkI, raw, p1, p2, pe, kp, tr, ti, i, j;

	// Quick return.
	if ( N === 0 || nrhs === 0 ) {
		return 0;
	}

	// Float64-view strides (each complex element is two doubles wide).
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const oaF = offsetA * 2;
	const obF = offsetB * 2;
	const oeF = offsetE * 2;
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Ev = reinterpret( e, 0 );

	if ( uplo === 'upper' ) {
		// Solve A*X = B, where A = P*U*D*U^T*P^T.

		// Apply P^T to B (k = N-1, ..., 0).
		for ( i = N - 1; i >= 0; i-- ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			kp = ( raw >= 0 ) ? raw : ~raw;
			if ( kp !== i ) {
				zswap( nrhs, B, strideB2, offsetB + ( i * strideB1 ), B, strideB2, offsetB + ( kp * strideB1 ) );
			}
		}

		// Compute (U \ P^T * B) -> B.
		ztrsm( 'left', 'upper', 'no-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Compute D \ B -> B.
		i = N - 1;
		while ( i >= 0 ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			if ( raw >= 0 ) {
				// 1x1 pivot block. Divide row i by A(i,i) (fully complex, NOT real).
				p1 = oaF + ( i * sa1 ) + ( i * sa2 );
				cmplx.divTo( CDIV, 0, 1.0, 0.0, Av[ p1 ], Av[ p1 + 1 ] );
				D_INV.re = CDIV[ 0 ];
				D_INV.im = CDIV[ 1 ];
				zscal( nrhs, D_INV, B, strideB2, offsetB + ( i * strideB1 ) );
			} else if ( i > 0 ) {
				// 2x2 pivot block; consume rows i-1 and i.
				// AKM1K = e(i)
				pe = oeF + ( i * strideE * 2 );
				akm1kR = Ev[ pe ];
				akm1kI = Ev[ pe + 1 ];

				// AKM1 = A(i-1,i-1) / AKM1K   (symmetric: A(i-1,i-1) is fully complex)
				p2 = oaF + ( ( i - 1 ) * sa1 ) + ( ( i - 1 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], akm1kR, akm1kI );
				akm1R = CDIV[ 0 ];
				akm1I = CDIV[ 1 ];

				// AK = A(i,i) / AKM1K   (no conjugation)
				p2 = oaF + ( i * sa1 ) + ( i * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], akm1kR, akm1kI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// DENOM = AKM1*AK - 1
				denomR = ( akm1R * akR ) - ( akm1I * akI ) - 1.0;
				denomI = ( akm1R * akI ) + ( akm1I * akR );

				for ( j = 0; j < nrhs; j++ ) {
					// BKM1 = B(i-1,j) / AKM1K
					p1 = obF + ( ( i - 1 ) * sb1 ) + ( j * sb2 );
					cmplx.divTo( CDIV, 0, Bv[ p1 ], Bv[ p1 + 1 ], akm1kR, akm1kI );
					bkm1R = CDIV[ 0 ];
					bkm1I = CDIV[ 1 ];

					// BK = B(i,j) / AKM1K   (no conjugation)
					p2 = obF + ( i * sb1 ) + ( j * sb2 );
					cmplx.divTo( CDIV, 0, Bv[ p2 ], Bv[ p2 + 1 ], akm1kR, akm1kI );
					bkR = CDIV[ 0 ];
					bkI = CDIV[ 1 ];

					// B(i-1,j) = (AK*BKM1 - BK) / DENOM
					tr = ( akR * bkm1R ) - ( akI * bkm1I ) - bkR;
					ti = ( akR * bkm1I ) + ( akI * bkm1R ) - bkI;
					cmplx.divTo( Bv, p1, tr, ti, denomR, denomI );

					// B(i,j) = (AKM1*BK - BKM1) / DENOM
					tr = ( akm1R * bkR ) - ( akm1I * bkI ) - bkm1R;
					ti = ( akm1R * bkI ) + ( akm1I * bkR ) - bkm1I;
					cmplx.divTo( Bv, p2, tr, ti, denomR, denomI );
				}
				i -= 1;
			}
			i -= 1;
		}

		// Compute (U^T \ B) -> B   (transpose, NOT conjugate-transpose).
		ztrsm( 'left', 'upper', 'transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Apply P to B (k = 0, ..., N-1).
		for ( i = 0; i < N; i++ ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			kp = ( raw >= 0 ) ? raw : ~raw;
			if ( kp !== i ) {
				zswap( nrhs, B, strideB2, offsetB + ( i * strideB1 ), B, strideB2, offsetB + ( kp * strideB1 ) );
			}
		}
	} else {
		// Solve A*X = B, where A = P*L*D*L^T*P^T.

		// Apply P^T to B (k = 0, ..., N-1).
		for ( i = 0; i < N; i++ ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			kp = ( raw >= 0 ) ? raw : ~raw;
			if ( kp !== i ) {
				zswap( nrhs, B, strideB2, offsetB + ( i * strideB1 ), B, strideB2, offsetB + ( kp * strideB1 ) );
			}
		}

		// Compute (L \ P^T * B) -> B.
		ztrsm( 'left', 'lower', 'no-transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Compute D \ B -> B.
		i = 0;
		while ( i < N ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			if ( raw >= 0 ) {
				// 1x1 pivot block. Divide row i by A(i,i).
				p1 = oaF + ( i * sa1 ) + ( i * sa2 );
				cmplx.divTo( CDIV, 0, 1.0, 0.0, Av[ p1 ], Av[ p1 + 1 ] );
				D_INV.re = CDIV[ 0 ];
				D_INV.im = CDIV[ 1 ];
				zscal( nrhs, D_INV, B, strideB2, offsetB + ( i * strideB1 ) );
			} else if ( i < N - 1 ) {
				// 2x2 pivot block; consume rows i and i+1.
				// AKM1K = e(i)
				pe = oeF + ( i * strideE * 2 );
				akm1kR = Ev[ pe ];
				akm1kI = Ev[ pe + 1 ];

				// AKM1 = A(i,i) / AKM1K   (no conjugation)
				p2 = oaF + ( i * sa1 ) + ( i * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], akm1kR, akm1kI );
				akm1R = CDIV[ 0 ];
				akm1I = CDIV[ 1 ];

				// AK = A(i+1,i+1) / AKM1K
				p2 = oaF + ( ( i + 1 ) * sa1 ) + ( ( i + 1 ) * sa2 );
				cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], akm1kR, akm1kI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// DENOM = AKM1*AK - 1
				denomR = ( akm1R * akR ) - ( akm1I * akI ) - 1.0;
				denomI = ( akm1R * akI ) + ( akm1I * akR );

				for ( j = 0; j < nrhs; j++ ) {
					// BKM1 = B(i,j) / AKM1K   (no conjugation)
					p1 = obF + ( i * sb1 ) + ( j * sb2 );
					cmplx.divTo( CDIV, 0, Bv[ p1 ], Bv[ p1 + 1 ], akm1kR, akm1kI );
					bkm1R = CDIV[ 0 ];
					bkm1I = CDIV[ 1 ];

					// BK = B(i+1,j) / AKM1K
					p2 = obF + ( ( i + 1 ) * sb1 ) + ( j * sb2 );
					cmplx.divTo( CDIV, 0, Bv[ p2 ], Bv[ p2 + 1 ], akm1kR, akm1kI );
					bkR = CDIV[ 0 ];
					bkI = CDIV[ 1 ];

					// B(i,j) = (AK*BKM1 - BK) / DENOM
					tr = ( akR * bkm1R ) - ( akI * bkm1I ) - bkR;
					ti = ( akR * bkm1I ) + ( akI * bkm1R ) - bkI;
					cmplx.divTo( Bv, p1, tr, ti, denomR, denomI );

					// B(i+1,j) = (AKM1*BK - BKM1) / DENOM
					tr = ( akm1R * bkR ) - ( akm1I * bkI ) - bkm1R;
					ti = ( akm1R * bkI ) + ( akm1I * bkR ) - bkm1I;
					cmplx.divTo( Bv, p2, tr, ti, denomR, denomI );
				}
				i += 1;
			}
			i += 1;
		}

		// Compute (L^T \ B) -> B   (transpose, NOT conjugate-transpose).
		ztrsm( 'left', 'lower', 'transpose', 'unit', N, nrhs, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );

		// Apply P to B (k = N-1, ..., 0).
		for ( i = N - 1; i >= 0; i-- ) {
			raw = IPIV[ offsetIPIV + ( i * strideIPIV ) ];
			kp = ( raw >= 0 ) ? raw : ~raw;
			if ( kp !== i ) {
				zswap( nrhs, B, strideB2, offsetB + ( i * strideB1 ), B, strideB2, offsetB + ( kp * strideB1 ) );
			}
		}
	}

	return 0;
}


// EXPORTS //

export default zsytrs3;
