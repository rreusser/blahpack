/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements, max-lines-per-function, max-len, max-lines */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret, hypot } from '../../../util.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zhemv from '../../../blas/zhemv/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const NCONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)
const CZERO = new Complex128( 0.0, 0.0 );


// MAIN //

/**
* Computes the inverse of a complex Hermitian matrix using the factorization `A = U*D*U**H` or `A = L*D*L**H` computed by zhetrf.
*
* ## Notes
*
* -   IPIV is 0-based. Negative values encode 2x2 pivot blocks via bitwise NOT (`~p`).
* -   A is a Complex128Array representing an N-by-N matrix in 2D storage.
* -   WORK is a Complex128Array of length `N`.
* -   Returns INFO: 0 = success, k > 0 = `D(k,k)` is zero (1-based).
*
* @private
* @param {MatrixTriangle} uplo - specifies whether upper or lower triangle is stored (`'upper'` or `'lower'`)
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - Hermitian matrix (overwritten with inverse)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from zhetrf (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Complex128Array} WORK - workspace array of length `N`
* @param {integer} strideWork - stride length for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @returns {integer} status code (0 = success)
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zhetri from '@rreusser/blahpack/lapack/zhetri';
*
* var A = new Complex128Array( [ 4.0, 0.0 ] );
* var IPIV = new Int32Array( [ 0 ] );
* var WORK = new Complex128Array( 1 );
*
* var info = zhetri.strided( 'upper', 1, A, 1, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
* // returns 0
*/
function zhetri( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let akkp1R, akkp1I, kstep, tempR, tempI, dotcR, dotcI, info, akp1, ak, kp, ip, p, q;
	let d, j, k, t;

	// All internal indices (k, kp) use 1-based Fortran convention.

	// Av is the Float64 reinterpretation; positions are 0-based Float64 indices.
	// A(i,j) in 1-based => Av[ oA + (i-1)*sa1 + (j-1)*sa2 ] (real part)

	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	info = 0;
	const upper = ( uplo === 'upper' );

	if ( N === 0 ) {
		return 0;
	}

	// Check that the diagonal of D is non-zero (singularity check)
	if ( upper ) {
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

	if ( upper ) {
		// Compute inv(A) from the factorization A = U*D*U**H
		k = 1;

		while ( k <= N ) {
			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block: invert diagonal
				// A(k,k) = 1.0 / real(A(k,k))
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ p ] = 1.0 / Av[ p ];
				Av[ p + 1 ] = 0.0;

				if ( k > 1 ) {
					// Copy column k (rows 1..k-1) to WORK
					zcopy( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );

					// A(1..k-1, k) = -A * WORK (Hermitian matvec)
					zhemv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ) );

					// A(k,k) -= real( conj(WORK) . A(1..k-1, k) )
					zdotcAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ p ] -= dotcR;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block
				// t = |A(k, k+1)| (complex modulus of off-diagonal)
				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				t = hypot( Av[ q ], Av[ q + 1 ] );

				// ak = real(A(k,k)) / t
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				ak = Av[ p ] / t;

				// akp1 = real(A(k+1,k+1)) / t
				q = oA + ( k * sa1 ) + ( k * sa2 );
				akp1 = Av[ q ] / t;

				// akkp1 = A(k, k+1) / t (complex)
				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				akkp1R = mixed.rdivRe( Av[ q ], Av[ q + 1 ], t );
				akkp1I = mixed.rdivIm( Av[ q ], Av[ q + 1 ], t );

				// d = t * (ak * akp1 - 1)
				d = t * ( ( ak * akp1 ) - 1.0 );

				// Invert the 2x2 block
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ p ] = akp1 / d;
				Av[ p + 1 ] = 0.0;

				q = oA + ( k * sa1 ) + ( k * sa2 );
				Av[ q ] = ak / d;
				Av[ q + 1 ] = 0.0;

				q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
				Av[ q ] = -mixed.rdivRe( akkp1R, akkp1I, d ); // Fortran's -AKKP1 / D is -( AKKP1 / D )
				Av[ q + 1 ] = -mixed.rdivIm( akkp1R, akkp1I, d );

				if ( k > 1 ) {
					// Process column k
					zcopy( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zhemv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ) );

					p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					zdotcAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ p ] -= dotcR;

					// A(k, k+1) -= zdotc(A col k, A col k+1)
					zdotcAssign( k - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( k * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					q = oA + ( ( k - 1 ) * sa1 ) + ( k * sa2 );
					Av[ q ] -= dotcR;
					Av[ q + 1 ] -= dotcI;

					// Process column k+1
					zcopy( k - 1, A, strideA1, offsetA + ( k * strideA2 ), WORK, strideWork, offsetWork );
					zhemv( uplo, k - 1, NCONE, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA2 ) );

					q = oA + ( k * sa1 ) + ( k * sa2 );
					zdotcAssign( k - 1, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ q ] -= dotcR;
				}
				kstep = 2;
			}

			// Interchange rows and columns kp and k
			kp = ( ip >= 0 ) ? ip + 1 : ( ~ip ) + 1; // 0-based IPIV -> 1-based kp
			if ( kp !== k ) {
				// Swap elements 1..kp-1 of columns k and kp
				zswap( kp - 1, A, strideA1, offsetA + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( ( kp - 1 ) * strideA2 ) );

				// Swap and conjugate elements between rows kp+1..k-1
				for ( j = kp + 1; j <= k - 1; j += 1 ) {
					// Temp = conj(A(j, k))
					p = oA + ( ( j - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( j - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = -Av[ p + 1 ];

					// A(j, k) = conj(A(kp, j))
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = -Av[ q + 1 ];

					// A(kp, j) = temp
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}

				// Conjugate A(kp, k)
				p = oA + ( ( kp - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ p + 1 ] = -Av[ p + 1 ];

				// Swap diagonal elements A(k,k) <-> A(kp,kp)
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
				tempR = Av[ p ];
				tempI = Av[ p + 1 ];
				Av[ p ] = Av[ q ];
				Av[ p + 1 ] = Av[ q + 1 ];
				Av[ q ] = tempR;
				Av[ q + 1 ] = tempI;

				if ( kstep === 2 ) {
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
			}

			k += kstep;
		}
	} else {
		// Lower triangle: compute inv(A) from A = L*D*L**H
		k = N;

		while ( k >= 1 ) {
			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block: invert diagonal
				// A(k,k) = 1.0 / real(A(k,k))
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ p ] = 1.0 / Av[ p ];
				Av[ p + 1 ] = 0.0;

				if ( k < N ) {
					// Copy column k (rows k+1..N) to WORK
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );

					// A(k+1..N, k) = -A_trailing * WORK
					zhemv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ) );

					// A(k,k) -= real( conj(WORK) . A(k+1..N, k) )
					zdotcAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ p ] -= dotcR;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block
				// t = |A(k, k-1)| (complex modulus of off-diagonal)
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				t = hypot( Av[ q ], Av[ q + 1 ] );

				// ak = real(A(k-1, k-1)) / t
				p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				ak = Av[ p ] / t;

				// akp1 = real(A(k, k)) / t
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				akp1 = Av[ q ] / t;

				// akkp1 = A(k, k-1) / t (complex)
				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				akkp1R = mixed.rdivRe( Av[ q ], Av[ q + 1 ], t );
				akkp1I = mixed.rdivIm( Av[ q ], Av[ q + 1 ], t );

				// d = t * (ak * akp1 - 1)
				d = t * ( ( ak * akp1 ) - 1.0 );

				// Invert the 2x2 block
				p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				Av[ p ] = akp1 / d;
				Av[ p + 1 ] = 0.0;

				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ q ] = ak / d;
				Av[ q + 1 ] = 0.0;

				q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
				Av[ q ] = -mixed.rdivRe( akkp1R, akkp1I, d ); // Fortran's -AKKP1 / D is -( AKKP1 / D )
				Av[ q + 1 ] = -mixed.rdivIm( akkp1R, akkp1I, d );

				if ( k < N ) {
					// Process column k
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), WORK, strideWork, offsetWork );
					zhemv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ) );

					q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					zdotcAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ q ] -= dotcR;

					// A(k, k-1) -= zdotc(A col k, A col k-1)
					zdotcAssign( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					q = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					Av[ q ] -= dotcR;
					Av[ q + 1 ] -= dotcI;

					// Process column k-1
					zcopy( N - k, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), WORK, strideWork, offsetWork );
					zhemv( uplo, N - k, NCONE, A, strideA1, strideA2, offsetA + ( k * strideA1 ) + ( k * strideA2 ), WORK, strideWork, offsetWork, CZERO, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ) );

					p = oA + ( ( k - 2 ) * sa1 ) + ( ( k - 2 ) * sa2 );
					zdotcAssign( N - k, WORK, strideWork, offsetWork, A, strideA1, offsetA + ( k * strideA1 ) + ( ( k - 2 ) * strideA2 ), DOT, 0 );
					dotcR = DOT[ 0 ];
					dotcI = DOT[ 1 ];
					Av[ p ] -= dotcR;
				}
				kstep = 2;
			}

			// Interchange rows and columns kp and k
			kp = ( ip >= 0 ) ? ip + 1 : ( ~ip ) + 1; // 0-based IPIV -> 1-based kp
			if ( kp !== k ) {
				// Swap elements after row kp (rows kp+1..N of columns k and kp)
				if ( kp < N ) {
					zswap( N - kp, A, strideA1, offsetA + ( kp * strideA1 ) + ( ( k - 1 ) * strideA2 ), A, strideA1, offsetA + ( kp * strideA1 ) + ( ( kp - 1 ) * strideA2 ) );
				}

				// Swap and conjugate elements between rows k+1..kp-1
				for ( j = k + 1; j <= kp - 1; j += 1 ) {
					// Temp = conj(A(j, k))
					p = oA + ( ( j - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
					q = oA + ( ( kp - 1 ) * sa1 ) + ( ( j - 1 ) * sa2 );
					tempR = Av[ p ];
					tempI = -Av[ p + 1 ];

					// A(j, k) = conj(A(kp, j))
					Av[ p ] = Av[ q ];
					Av[ p + 1 ] = -Av[ q + 1 ];

					// A(kp, j) = temp
					Av[ q ] = tempR;
					Av[ q + 1 ] = tempI;
				}

				// Conjugate A(kp, k)
				p = oA + ( ( kp - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				Av[ p + 1 ] = -Av[ p + 1 ];

				// Swap diagonal elements A(k,k) <-> A(kp,kp)
				p = oA + ( ( k - 1 ) * sa1 ) + ( ( k - 1 ) * sa2 );
				q = oA + ( ( kp - 1 ) * sa1 ) + ( ( kp - 1 ) * sa2 );
				tempR = Av[ p ];
				tempI = Av[ p + 1 ];
				Av[ p ] = Av[ q ];
				Av[ p + 1 ] = Av[ q + 1 ];
				Av[ q ] = tempR;
				Av[ q + 1 ] = tempI;

				if ( kstep === 2 ) {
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
			}

			k -= kstep;
		}
	}

	return info;
}


// EXPORTS //

export default zhetri;
