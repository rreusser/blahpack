/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zhpmv from '../../../blas/zhpmv/lib/base.js';
import zhpr2 from '../../../blas/zhpr2/lib/base.js';
import ztpmv from '../../../blas/ztpmv/lib/base.js';
import ztpsv from '../../../blas/ztpsv/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// ZDOTC results: filled by zdotcAssign and read back right after the call
const DOT = new Float64Array( 2 );

// CT, the ZAXPY scalar: set once, then read by the ZAXPY calls around ZHPR2 (no routine zhpgst calls can call zhpgst)
const CT = { 're': 0.0, 'im': 0.0 };

const CONE = new Complex128( 1.0, 0.0 );
const CNONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)


// MAIN //

/**
* Reduces a complex Hermitian-definite generalized eigenproblem to standard form, using packed storage.
*
* If `itype = 1`, the problem is `A*x = lambda*B*x`,
* and A is overwritten by `inv(U**H)*A*inv(U)` or `inv(L)*A*inv(L**H)`.
*
* If `itype = 2` or `3`, the problem is `A*B*x = lambda*x` or `B*A*x = lambda*x`,
* and A is overwritten by `U*A*U**H` or `L**H*A*L`.
*
* B must have been previously factorized as `U**H*U` or `L*L**H` by `zpptrf`.
*
* @private
* @param {integer} itype - problem type (1, 2, or 3)
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Complex128Array} AP - input/output Hermitian matrix in packed storage
* @param {integer} strideAP - stride length for `AP` (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (in complex elements)
* @param {Complex128Array} BP - triangular factor from Cholesky factorization of B in packed storage
* @param {integer} strideBP - stride length for `BP` (in complex elements)
* @param {NonNegativeInteger} offsetBP - starting index for `BP` (in complex elements)
* @returns {integer} info - 0 if successful
*/
function zhpgst( itype, uplo, N, AP, strideAP, offsetAP, BP, strideBP, offsetBP ) {
	let k1k1, j1j1, ajj, akk, bjj, bkk, ctr, cti, jj, kk, xr, xi, j1, k1, p, j, k;

	if ( N === 0 ) {
		return 0;
	}

	const upper = ( uplo === 'upper' );

	// Reinterpret Complex128Arrays as Float64Arrays for direct element access:
	const APv = reinterpret( AP, 0 );
	const BPv = reinterpret( BP, 0 );

	// Convert complex-element strides/offsets to Float64 strides/offsets:
	const sap = strideAP * 2;
	const sbp = strideBP * 2;
	const oap = offsetAP * 2;
	const obp = offsetBP * 2;

	if ( itype === 1 ) {
		if ( upper ) {
			// Compute inv(U**H)*A*inv(U)
			// jj is 0-based complex-element index of A(j,j) in packed upper storage
			jj = 0;
			for ( j = 1; j <= N; j++ ) {
				j1 = jj;       // 0-based complex index of A(1,j)
				jj += j;       // after: jj-1 is 0-based complex index of A(j,j)

				// Ensure diagonal is real (Hermitian property):
				APv[ oap + ( ( jj - 1 ) * sap ) + 1 ] = 0.0;

				bjj = BPv[ obp + ( ( jj - 1 ) * sbp ) ];

				// ZTPSV( 'U', 'Conjugate transpose', 'Non-unit', j, BP, AP(J1), 1 )
				ztpsv( uplo, 'conjugate-transpose', 'non-unit', j, BP, strideBP, offsetBP, AP, strideAP, offsetAP + ( j1 * strideAP ) );

				// ZHPMV( 'U', j-1, -CONE, AP, BP(J1), 1, CONE, AP(J1), 1 )
				if ( j - 1 > 0 ) {
					zhpmv( uplo, j - 1, CNONE, AP, strideAP, offsetAP, BP, strideBP, offsetBP + ( j1 * strideBP ), CONE, AP, strideAP, offsetAP + ( j1 * strideAP ) );
				}

				// ZDSCAL( j-1, 1/BJJ, AP(J1), 1 )
				if ( j - 1 > 0 ) {
					zdscal( j - 1, 1.0 / bjj, AP, strideAP, offsetAP + ( j1 * strideAP ) );
				}

				// AP(JJ) = ( AP(JJ)-ZDOTC( J-1, AP(J1), 1, BP(J1), 1 ) ) / BJJ: a complex value over the real BJJ
				zdotcAssign( j - 1, AP, strideAP, offsetAP + ( j1 * strideAP ), BP, strideBP, offsetBP + ( j1 * strideBP ), DOT, 0 );
				p = oap + ( ( jj - 1 ) * sap );
				xr = APv[ p ] - DOT[ 0 ];
				xi = APv[ p + 1 ] - DOT[ 1 ];
				APv[ p ] = mixed.rdivRe( xr, xi, bjj );
				APv[ p + 1 ] = mixed.rdivIm( xr, xi, bjj );
			}
		} else {
			// Compute inv(L)*A*inv(L**H)
			// kk is 0-based complex-element index of A(k,k) in packed lower storage
			kk = 0;
			for ( k = 1; k <= N; k++ ) {
				k1k1 = kk + N - k + 1; // 0-based complex index of A(k+1,k+1)

				akk = APv[ oap + ( kk * sap ) ];
				bkk = BPv[ obp + ( kk * sbp ) ];
				akk /= ( bkk * bkk );
				APv[ oap + ( kk * sap ) ] = akk;
				APv[ oap + ( kk * sap ) + 1 ] = 0.0;
				if ( k < N ) {
					// ZDSCAL( N-K, 1/BKK, AP(KK+1), 1 )
					zdscal( N - k, 1.0 / bkk, AP, strideAP, offsetAP + ( ( kk + 1 ) * strideAP ) );

					CT.re = -0.5 * akk;

					// ZAXPY( N-K, CT, BP(KK+1), 1, AP(KK+1), 1 )
					zaxpy( N - k, CT, BP, strideBP, offsetBP + ( ( kk + 1 ) * strideBP ), AP, strideAP, offsetAP + ( ( kk + 1 ) * strideAP ) );

					// ZHPR2( 'L', N-K, -CONE, AP(KK+1), 1, BP(KK+1), 1, AP(K1K1) )
					zhpr2( uplo, N - k, CNONE, AP, strideAP, offsetAP + ( ( kk + 1 ) * strideAP ), BP, strideBP, offsetBP + ( ( kk + 1 ) * strideBP ), AP, strideAP, offsetAP + ( k1k1 * strideAP ) );

					// ZAXPY( N-K, CT, BP(KK+1), 1, AP(KK+1), 1 )
					zaxpy( N - k, CT, BP, strideBP, offsetBP + ( ( kk + 1 ) * strideBP ), AP, strideAP, offsetAP + ( ( kk + 1 ) * strideAP ) );

					// ZTPSV( 'L', 'No transpose', 'Non-unit', N-K, BP(K1K1), AP(KK+1), 1 )
					ztpsv( uplo, 'no-transpose', 'non-unit', N - k, BP, strideBP, offsetBP + ( k1k1 * strideBP ), AP, strideAP, offsetAP + ( ( kk + 1 ) * strideAP ) );
				}
				kk = k1k1;
			}
		}
	} else if ( upper ) {
		// Compute U*A*U**H
		// kk is 0-based complex-element index of A(k,k) in packed upper storage
		kk = 0;
		for ( k = 1; k <= N; k++ ) {
			k1 = kk;          // 0-based complex index of A(1,k)
			kk += k;           // after: kk-1 is 0-based complex index of A(k,k)

			akk = APv[ oap + ( ( kk - 1 ) * sap ) ];
			bkk = BPv[ obp + ( ( kk - 1 ) * sbp ) ];

			// ZTPMV( 'U', 'No transpose', 'Non-unit', k-1, BP, AP(K1), 1 )
			if ( k - 1 > 0 ) {
				ztpmv( uplo, 'no-transpose', 'non-unit', k - 1, BP, strideBP, offsetBP, AP, strideAP, offsetAP + ( k1 * strideAP ) );
			}

			CT.re = 0.5 * akk;

			// ZAXPY( k-1, CT, BP(K1), 1, AP(K1), 1 )
			if ( k - 1 > 0 ) {
				zaxpy( k - 1, CT, BP, strideBP, offsetBP + ( k1 * strideBP ), AP, strideAP, offsetAP + ( k1 * strideAP ) );
			}

			// ZHPR2( 'U', k-1, CONE, AP(K1), 1, BP(K1), 1, AP )
			if ( k - 1 > 0 ) {
				zhpr2( uplo, k - 1, CONE, AP, strideAP, offsetAP + ( k1 * strideAP ), BP, strideBP, offsetBP + ( k1 * strideBP ), AP, strideAP, offsetAP );
			}

			// ZAXPY( k-1, CT, BP(K1), 1, AP(K1), 1 )
			if ( k - 1 > 0 ) {
				zaxpy( k - 1, CT, BP, strideBP, offsetBP + ( k1 * strideBP ), AP, strideAP, offsetAP + ( k1 * strideAP ) );
			}

			// ZDSCAL( k-1, BKK, AP(K1), 1 )
			if ( k - 1 > 0 ) {
				zdscal( k - 1, bkk, AP, strideAP, offsetAP + ( k1 * strideAP ) );
			}

			// AP(KK) = AKK * BKK^2
			APv[ oap + ( ( kk - 1 ) * sap ) ] = akk * ( bkk * bkk ); // Fortran: AKK*(BKK*BKK)
			APv[ oap + ( ( kk - 1 ) * sap ) + 1 ] = 0.0;
		}
	} else {
		// Compute L**H*A*L
		// jj is 0-based complex-element index of A(j,j) in packed lower storage
		jj = 0;
		for ( j = 1; j <= N; j++ ) {
			j1j1 = jj + N - j + 1; // 0-based complex index of A(j+1,j+1)

			ajj = APv[ oap + ( jj * sap ) ];
			bjj = BPv[ obp + ( jj * sbp ) ];

			// AP(JJ) = AJJ*BJJ + ZDOTC( N-J, AP(JJ+1), 1, BP(JJ+1), 1 ) — full complex (ZTPMV uses it below)
			if ( N - j > 0 ) {
				zdotcAssign( N - j, AP, strideAP, offsetAP + ( ( jj + 1 ) * strideAP ), BP, strideBP, offsetBP + ( ( jj + 1 ) * strideBP ), DOT, 0 );
				ctr = DOT[ 0 ];
				cti = DOT[ 1 ];
			} else {
				ctr = 0.0;
				cti = 0.0;
			}
			APv[ oap + ( jj * sap ) ] = ( ajj * bjj ) + ctr;
			APv[ oap + ( jj * sap ) + 1 ] = 0.0 + cti; // the real AJJ*BJJ promoted to ( r, +0 )

			// ZDSCAL( N-J, BJJ, AP(JJ+1), 1 )
			if ( N - j > 0 ) {
				zdscal( N - j, bjj, AP, strideAP, offsetAP + ( ( jj + 1 ) * strideAP ) );
			}

			// ZHPMV( 'L', N-J, CONE, AP(J1J1), BP(JJ+1), 1, CONE, AP(JJ+1), 1 )
			if ( N - j > 0 ) {
				zhpmv( uplo, N - j, CONE, AP, strideAP, offsetAP + ( j1j1 * strideAP ), BP, strideBP, offsetBP + ( ( jj + 1 ) * strideBP ), CONE, AP, strideAP, offsetAP + ( ( jj + 1 ) * strideAP ) );
			}

			// ZTPMV( 'L', 'Conjugate transpose', 'Non-unit', N-J+1, BP(JJ), AP(JJ), 1 )
			ztpmv( uplo, 'conjugate-transpose', 'non-unit', N - j + 1, BP, strideBP, offsetBP + ( jj * strideBP ), AP, strideAP, offsetAP + ( jj * strideAP ) );

			jj = j1j1;
		}
	}
	return 0;
}


// EXPORTS //

export default zhpgst;
