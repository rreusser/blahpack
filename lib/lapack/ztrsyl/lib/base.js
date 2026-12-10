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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlange from '../../zlange/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import { zdotuAssign } from '../../../blas/zdotu/lib/base.js';
import zladiv from '../../zladiv/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const ONE = 1.0;
const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' );
const DUM = new Float64Array( 1 );

// Scratch Complex128Array buffers for zladiv calls:
const ZLADIV_X = new Complex128Array( 1 );
const ZLADIV_Y = new Complex128Array( 1 );
const ZLADIV_OUT = new Complex128Array( 1 );
const ZLADIV_Xv = reinterpret( ZLADIV_X, 0 );
const ZLADIV_Yv = reinterpret( ZLADIV_Y, 0 );
const ZLADIV_OUTv = reinterpret( ZLADIV_OUT, 0 );


// MAIN //

/**
* Solves the complex Sylvester matrix equation: op(A)·X + X·op(B) = scale·C or op(A)·X - X·op(B) = scale·C.
*
*   op(A)·X + X·op(B) = scale·C  (when isgn = +1)
*   op(A)·X - X·op(B) = scale·C  (when isgn = -1)
*
* where op(A) = A or A**H, and A and B are both upper triangular. A is
* M-by-M and B is N-by-N; the right hand side C and the solution X are
* M-by-N; and scale is an output scale factor, set <= 1 to avoid overflow.
*
* @private
* @param {('no-transpose'|'conjugate-transpose')} trana - `'no-transpose'` or `'conjugate-transpose'` of A
* @param {('no-transpose'|'conjugate-transpose')} tranb - `'no-transpose'` or `'conjugate-transpose'` of B
* @param {integer} isgn - +1 or -1
* @param {NonNegativeInteger} M - order of matrix A, rows of C
* @param {NonNegativeInteger} N - order of matrix B, columns of C
* @param {Complex128Array} A - upper triangular matrix A (M-by-M)
* @param {integer} strideA1 - stride of first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} B - upper triangular matrix B (N-by-N)
* @param {integer} strideB1 - stride of first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (in complex elements)
* @param {Complex128Array} C - M-by-N right hand side, overwritten with solution X
* @param {integer} strideC1 - stride of first dimension of C (in complex elements)
* @param {integer} strideC2 - stride of second dimension of C (in complex elements)
* @param {NonNegativeInteger} offsetC - starting index for C (in complex elements)
* @param {Float64Array} scale - output: scale[0] = scaling factor
* @returns {integer} info (0 = success, 1 = perturbed)
*/
function ztrsyl( trana, tranb, isgn, M, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, scale ) {
	let scaloc, info, sumlR, sumlI, sumrR, sumrI, da11, db, j, k, l, vr, vi, ar, ai;

	const notrna = ( trana === 'no-transpose' );
	const notrnb = ( tranb === 'no-transpose' );

	info = 0;
	scale[ 0 ] = ONE;

	// Quick return
	if ( M === 0 || N === 0 ) {
		return 0;
	}

	// Set constants
	const smlnum = SMLNUM * ( M * N ) / EPS;
	const bignum = ONE / smlnum;
	const smin = maxnum( maxnum( smlnum, EPS * zlange( 'max', M, M, A, strideA1, strideA2, offsetA, DUM, 1, 0 ) ), EPS * zlange( 'max', N, N, B, strideB1, strideB2, offsetB, DUM, 1, 0 ) );
	const sgn = isgn;

	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	const cv = reinterpret( C, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oC = offsetC * 2;

	if ( notrna && notrnb ) {
		// Solve A*X + ISGN*X*B = scale*C
		for ( l = 0; l < N; l++ ) {
			for ( k = M - 1; k >= 0; k-- ) {
				// SUML = ZDOTU( M-K-1, A(K, K+1), LDA, C(K+1, L), 1 )
				zdotuAssign( M - k - 1, A, strideA2, offsetA + k * strideA1 + ( k + 1 ) * strideA2, C, strideC1, offsetC + ( k + 1 ) * strideC1 + l * strideC2, DOT, 0 );
				sumlR = DOT[ 0 ];
				sumlI = DOT[ 1 ];

				// SUMR = ZDOTU( L, C(K, 0), LDC, B(0, L), 1 )
				zdotuAssign( l, C, strideC2, offsetC + k * strideC1, B, strideB1, offsetB + l * strideB2, DOT, 0 );
				sumrR = DOT[ 0 ];
				sumrI = DOT[ 1 ];

				// VEC = C(K,L) - (SUML + SGN*SUMR)
				vr = cv[ oC + k * sc1 + l * sc2 ] - ( sumlR + mixed.rmulRe( sgn, sumrR, sumrI ) );
				vi = cv[ oC + k * sc1 + l * sc2 + 1 ] - ( sumlI + mixed.rmulIm( sgn, sumrR, sumrI ) );

				scaloc = ONE;

				// A11 = A(K,K) + SGN*B(L,L)
				ar = av[ oA + k * sa1 + k * sa2 ] + mixed.rmulRe( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );
				ai = av[ oA + k * sa1 + k * sa2 + 1 ] + mixed.rmulIm( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );
				da11 = Math.abs( ar ) + Math.abs( ai );
				if ( da11 <= smin ) {
					ar = smin;
					ai = 0.0;
					da11 = smin;
					info = 1;
				}
				db = Math.abs( vr ) + Math.abs( vi );
				if ( da11 < ONE && db > ONE ) {
					if ( db > bignum * da11 ) {
						scaloc = ONE / db;
					}
				}

				// X11 = ZLADIV( VEC * SCALOC, A11 )
				ZLADIV_Xv[ 0 ] = mixed.rmulRe( scaloc, vr, vi );
				ZLADIV_Xv[ 1 ] = mixed.rmulIm( scaloc, vr, vi );
				ZLADIV_Yv[ 0 ] = ar;
				ZLADIV_Yv[ 1 ] = ai;
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );

				if ( scaloc !== ONE ) {
					for ( j = 0; j < N; j++ ) {
						zdscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
					}
					scale[ 0 ] *= scaloc;
				}
				cv[ oC + k * sc1 + l * sc2 ] = ZLADIV_OUTv[ 0 ];
				cv[ oC + k * sc1 + l * sc2 + 1 ] = ZLADIV_OUTv[ 1 ];
			}
		}
	} else if ( !notrna && notrnb ) {
		// Solve A**H*X + ISGN*X*B = scale*C
		for ( l = 0; l < N; l++ ) {
			for ( k = 0; k < M; k++ ) {
				// SUML = ZDOTC( K, A(0,K), 1, C(0,L), 1 )
				zdotcAssign( k, A, strideA1, offsetA + k * strideA2, C, strideC1, offsetC + l * strideC2, DOT, 0 );
				sumlR = DOT[ 0 ];
				sumlI = DOT[ 1 ];

				// SUMR = ZDOTU( L, C(K, 0), LDC, B(0, L), 1 )
				zdotuAssign( l, C, strideC2, offsetC + k * strideC1, B, strideB1, offsetB + l * strideB2, DOT, 0 );
				sumrR = DOT[ 0 ];
				sumrI = DOT[ 1 ];

				vr = cv[ oC + k * sc1 + l * sc2 ] - ( sumlR + mixed.rmulRe( sgn, sumrR, sumrI ) );
				vi = cv[ oC + k * sc1 + l * sc2 + 1 ] - ( sumlI + mixed.rmulIm( sgn, sumrR, sumrI ) );

				scaloc = ONE;

				// A11 = CONJG(A(K,K)) + SGN*B(L,L)
				ar = av[ oA + k * sa1 + k * sa2 ];
				ai = -av[ oA + k * sa1 + k * sa2 + 1 ]; // conjugate
				ar += mixed.rmulRe( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );
				ai += mixed.rmulIm( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );
				da11 = Math.abs( ar ) + Math.abs( ai );
				if ( da11 <= smin ) {
					ar = smin;
					ai = 0.0;
					da11 = smin;
					info = 1;
				}
				db = Math.abs( vr ) + Math.abs( vi );
				if ( da11 < ONE && db > ONE ) {
					if ( db > bignum * da11 ) {
						scaloc = ONE / db;
					}
				}

				ZLADIV_Xv[ 0 ] = mixed.rmulRe( scaloc, vr, vi );
				ZLADIV_Xv[ 1 ] = mixed.rmulIm( scaloc, vr, vi );
				ZLADIV_Yv[ 0 ] = ar;
				ZLADIV_Yv[ 1 ] = ai;
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );

				if ( scaloc !== ONE ) {
					for ( j = 0; j < N; j++ ) {
						zdscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
					}
					scale[ 0 ] *= scaloc;
				}
				cv[ oC + k * sc1 + l * sc2 ] = ZLADIV_OUTv[ 0 ];
				cv[ oC + k * sc1 + l * sc2 + 1 ] = ZLADIV_OUTv[ 1 ];
			}
		}
	} else if ( !notrna && !notrnb ) {
		// Solve A**H*X + ISGN*X*B**H = C
		for ( l = N - 1; l >= 0; l-- ) {
			for ( k = 0; k < M; k++ ) {
				// SUML = ZDOTC( K, A(0,K), 1, C(0,L), 1 )
				zdotcAssign( k, A, strideA1, offsetA + k * strideA2, C, strideC1, offsetC + l * strideC2, DOT, 0 );
				sumlR = DOT[ 0 ];
				sumlI = DOT[ 1 ];

				// SUMR = ZDOTC( N-L-1, C(K, L+1), LDC, B(L, L+1), LDB )
				zdotcAssign( N - l - 1, C, strideC2, offsetC + k * strideC1 + ( l + 1 ) * strideC2, B, strideB2, offsetB + l * strideB1 + ( l + 1 ) * strideB2, DOT, 0 );
				sumrR = DOT[ 0 ];
				sumrI = DOT[ 1 ];

				// VEC = C(K,L) - (SUML + SGN*CONJG(SUMR))
				vr = cv[ oC + k * sc1 + l * sc2 ] - ( sumlR + mixed.rmulRe( sgn, sumrR, -sumrI ) );
				vi = cv[ oC + k * sc1 + l * sc2 + 1 ] - ( sumlI + mixed.rmulIm( sgn, sumrR, -sumrI ) );

				scaloc = ONE;

				// A11 = CONJG( A(K,K) + SGN*B(L,L) )
				ar = av[ oA + k * sa1 + k * sa2 ] + mixed.rmulRe( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );
				ai = av[ oA + k * sa1 + k * sa2 + 1 ] + mixed.rmulIm( sgn, bv[ oB + l * sb1 + l * sb2 ], bv[ oB + l * sb1 + l * sb2 + 1 ] );

				// Conjugate
				ai = -ai;
				ar = ar; // eslint-disable-line no-self-assign
				da11 = Math.abs( ar ) + Math.abs( ai );
				if ( da11 <= smin ) {
					ar = smin;
					ai = 0.0;
					da11 = smin;
					info = 1;
				}
				db = Math.abs( vr ) + Math.abs( vi );
				if ( da11 < ONE && db > ONE ) {
					if ( db > bignum * da11 ) {
						scaloc = ONE / db;
					}
				}

				ZLADIV_Xv[ 0 ] = mixed.rmulRe( scaloc, vr, vi );
				ZLADIV_Xv[ 1 ] = mixed.rmulIm( scaloc, vr, vi );
				ZLADIV_Yv[ 0 ] = ar;
				ZLADIV_Yv[ 1 ] = ai;
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );

				if ( scaloc !== ONE ) {
					for ( j = 0; j < N; j++ ) {
						zdscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
					}
					scale[ 0 ] *= scaloc;
				}
				cv[ oC + k * sc1 + l * sc2 ] = ZLADIV_OUTv[ 0 ];
				cv[ oC + k * sc1 + l * sc2 + 1 ] = ZLADIV_OUTv[ 1 ];
			}
		}
	} else if ( notrna && !notrnb ) {
		// Solve A*X + ISGN*X*B**H = C
		for ( l = N - 1; l >= 0; l-- ) {
			for ( k = M - 1; k >= 0; k-- ) {
				// SUML = ZDOTU( M-K-1, A(K, K+1), LDA, C(K+1, L), 1 )
				zdotuAssign( M - k - 1, A, strideA2, offsetA + k * strideA1 + ( k + 1 ) * strideA2, C, strideC1, offsetC + ( k + 1 ) * strideC1 + l * strideC2, DOT, 0 );
				sumlR = DOT[ 0 ];
				sumlI = DOT[ 1 ];

				// SUMR = ZDOTC( N-L-1, C(K, L+1), LDC, B(L, L+1), LDB )
				zdotcAssign( N - l - 1, C, strideC2, offsetC + k * strideC1 + ( l + 1 ) * strideC2, B, strideB2, offsetB + l * strideB1 + ( l + 1 ) * strideB2, DOT, 0 );
				sumrR = DOT[ 0 ];
				sumrI = DOT[ 1 ];

				// VEC = C(K,L) - (SUML + SGN*CONJG(SUMR))
				vr = cv[ oC + k * sc1 + l * sc2 ] - ( sumlR + mixed.rmulRe( sgn, sumrR, -sumrI ) );
				vi = cv[ oC + k * sc1 + l * sc2 + 1 ] - ( sumlI + mixed.rmulIm( sgn, sumrR, -sumrI ) );

				scaloc = ONE;

				// A11 = A(K,K) + SGN*CONJG(B(L,L))
				ar = av[ oA + k * sa1 + k * sa2 ] + mixed.rmulRe( sgn, bv[ oB + l * sb1 + l * sb2 ], -bv[ oB + l * sb1 + l * sb2 + 1 ] );
				ai = av[ oA + k * sa1 + k * sa2 + 1 ] + mixed.rmulIm( sgn, bv[ oB + l * sb1 + l * sb2 ], -bv[ oB + l * sb1 + l * sb2 + 1 ] );
				da11 = Math.abs( ar ) + Math.abs( ai );
				if ( da11 <= smin ) {
					ar = smin;
					ai = 0.0;
					da11 = smin;
					info = 1;
				}
				db = Math.abs( vr ) + Math.abs( vi );
				if ( da11 < ONE && db > ONE ) {
					if ( db > bignum * da11 ) {
						scaloc = ONE / db;
					}
				}

				ZLADIV_Xv[ 0 ] = mixed.rmulRe( scaloc, vr, vi );
				ZLADIV_Xv[ 1 ] = mixed.rmulIm( scaloc, vr, vi );
				ZLADIV_Yv[ 0 ] = ar;
				ZLADIV_Yv[ 1 ] = ai;
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );

				if ( scaloc !== ONE ) {
					for ( j = 0; j < N; j++ ) {
						zdscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
					}
					scale[ 0 ] *= scaloc;
				}
				cv[ oC + k * sc1 + l * sc2 ] = ZLADIV_OUTv[ 0 ];
				cv[ oC + k * sc1 + l * sc2 + 1 ] = ZLADIV_OUTv[ 1 ];
			}
		}
	}

	return info;
}


// EXPORTS //

export default ztrsyl;
