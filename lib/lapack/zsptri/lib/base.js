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
import { reinterpret } from '../../../util.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import { zdotuAssign } from '../../../blas/zdotu/lib/base.js';
import zspmv from '../../zspmv/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

// the reference's -ONE, ONE = (1, 0) complex: negating it gives (-1, -0)
const NCONE = new Complex128( -1.0, -0.0 );
const CZERO = new Complex128( 0.0, 0.0 );

// Scratch for complex quotients the reference keeps in a scalar:
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Computes the inverse of a complex symmetric matrix in packed storage using the factorization `A = U * D * U^T` or `A = L * D * L^T` computed by `zsptrf`.
*
* ## Notes
*
* -   IPIV is 0-based. Negative values encode 2x2 pivot blocks via bitwise NOT (`~p`).
* -   AP is a Complex128Array of length `N*(N+1)/2` in packed format.
* -   WORK is a Complex128Array of length `N`.
* -   Returns INFO: 0 = success, k > 0 = `D(k,k)` is zero (1-based).
* -   Symmetric (NOT Hermitian): uses zdotu (no conjugation), zspmv, and no conjugation in swaps.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether upper or lower triangle is stored (`'upper'` or `'lower'`)
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} AP - packed symmetric matrix (overwritten with inverse)
* @param {integer} strideAP - stride length for `AP` (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from zsptrf (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Complex128Array} WORK - workspace array of length `N`
* @param {integer} strideWork - stride length for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @returns {integer} status code (0 = success)
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zsptri from '@rreusser/blahpack/lapack/zsptri';
*
* var AP = new Complex128Array( [ 4.0, 2.0 ] );
* var IPIV = new Int32Array( [ 0 ] );
* var WORK = new Complex128Array( 1 );
*
* var info = zsptri.strided( 'upper', 1, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
* // returns 0
*/
function zsptri( uplo, N, AP, strideAP, offsetAP, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let akkp1R, akkp1I, kcnext, kstep, tempR, tempI, akp1R, akp1I, mulR, mulI;
	let dotuR, dotuI, info, npp, kpc, akR, akI, tR, tI, dR, dI, kp, kx, kc, ip, j;
	let k, p, q;

	// All internal indices (k, kc, kcnext, kpc, kx, kp) use 1-based Fortran convention.

	// APv is the Float64 reinterpretation; positions are 0-based Float64 indices.

	// Computed as: oAP + (pos - 1) * sap, where pos is 1-based complex position.

	const APv = reinterpret( AP, 0 );
	const sap = strideAP * 2;
	const oAP = offsetAP * 2;
	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	// Check that the diagonal of D is non-zero (singularity check)
	if ( uplo === 'upper' ) {
		kp = ( ( N * ( N + 1 ) / 2 )|0 );
		for ( info = N; info >= 1; info -= 1 ) {
			ip = IPIV[ offsetIPIV + ( ( info - 1 ) * strideIPIV ) ];
			if ( ip >= 0 && APv[ oAP + ( ( kp - 1 ) * sap ) ] === 0.0 && APv[ oAP + ( ( kp - 1 ) * sap ) + 1 ] === 0.0 ) {
				return info;
			}
			kp -= info;
		}
	} else {
		kp = 1;
		for ( info = 1; info <= N; info += 1 ) {
			ip = IPIV[ offsetIPIV + ( ( info - 1 ) * strideIPIV ) ];
			if ( ip >= 0 && APv[ oAP + ( ( kp - 1 ) * sap ) ] === 0.0 && APv[ oAP + ( ( kp - 1 ) * sap ) + 1 ] === 0.0 ) {
				return info;
			}
			kp += N - info + 1;
		}
	}
	info = 0;

	if ( uplo === 'upper' ) {
		// Compute inv(A) from the factorization A = U*D*U^T
		k = 1;
		kc = 1;

		while ( k <= N ) {
			kcnext = kc + k;

			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block: invert the diagonal (complex reciprocal)
				p = oAP + ( ( kc + k - 2 ) * sap );
				cmplx.divTo( APv, p, 1.0, 0.0, APv[ p ], APv[ p + 1 ] );

				if ( k > 1 ) {
					zcopy( k - 1, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, k - 1, NCONE, AP, strideAP, offsetAP, WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ) );
					zdotuAssign( k - 1, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block: invert the 2x2 diagonal block
				// T = AP(kcnext+k-1) (complex value, NOT abs)
				p = oAP + ( ( kcnext + k - 2 ) * sap );
				tR = APv[ p ];
				tI = APv[ p + 1 ];

				// AK = AP(kc+k-1) / T
				cmplx.divTo( CDIV, 0, APv[ oAP + ( ( kc + k - 2 ) * sap ) ], APv[ oAP + ( ( kc + k - 2 ) * sap ) + 1 ], tR, tI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// AKP1 = AP(kcnext+k) / T
				cmplx.divTo( CDIV, 0, APv[ oAP + ( ( kcnext + k - 1 ) * sap ) ], APv[ oAP + ( ( kcnext + k - 1 ) * sap ) + 1 ], tR, tI );
				akp1R = CDIV[ 0 ];
				akp1I = CDIV[ 1 ];

				// AKKP1 = AP(kcnext+k-1) / T: T / T, which need not be exactly 1
				cmplx.divTo( CDIV, 0, APv[ p ], APv[ p + 1 ], tR, tI );
				akkp1R = CDIV[ 0 ];
				akkp1I = CDIV[ 1 ];

				// D = T * (AK*AKP1 - 1)
				mulR = ( ( akR * akp1R ) - ( akI * akp1I ) ) - 1.0;
				mulI = ( akR * akp1I ) + ( akI * akp1R );
				dR = ( tR * mulR ) - ( tI * mulI );
				dI = ( tR * mulI ) + ( tI * mulR );

				// AP(kc+k-1) = AKP1 / D
				cmplx.divTo( APv, oAP + ( ( kc + k - 2 ) * sap ), akp1R, akp1I, dR, dI );

				// AP(kcnext+k) = AK / D
				cmplx.divTo( APv, oAP + ( ( kcnext + k - 1 ) * sap ), akR, akI, dR, dI );

				// AP(kcnext+k-1) = -AKKP1 / D (p still addresses it)
				cmplx.divTo( APv, p, akkp1R, akkp1I, dR, dI );
				APv[ p ] = -APv[ p ];
				APv[ p + 1 ] = -APv[ p + 1 ];

				if ( k > 1 ) {
					// Process column k
					zcopy( k - 1, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, k - 1, NCONE, AP, strideAP, offsetAP, WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ) );

					p = oAP + ( ( kc + k - 2 ) * sap );
					zdotuAssign( k - 1, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;

					// AP(kcnext+k-1) -= ZDOTU(AP col k, AP col k+1)
					zdotuAssign( k - 1, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), AP, strideAP, offsetAP + ( ( kcnext - 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					p = oAP + ( ( kcnext + k - 2 ) * sap );
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;

					// Process column k+1
					zcopy( k - 1, AP, strideAP, offsetAP + ( ( kcnext - 1 ) * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, k - 1, NCONE, AP, strideAP, offsetAP, WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( ( kcnext - 1 ) * strideAP ) );

					zdotuAssign( k - 1, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( ( kcnext - 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					p = oAP + ( ( kcnext + k - 1 ) * sap );
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;
				}
				kstep = 2;
				kcnext += k + 1;
			}

			// Interchange rows and columns kp and k (NO conjugation for symmetric)
			kp = ( ip >= 0 ) ? ip + 1 : ( ~ip ) + 1; // 0-based IPIV -> 1-based kp
			if ( kp !== k ) {
				kpc = ( ( ( kp - 1 ) * kp / 2 )|0 ) + 1;

				// Swap elements 1..kp-1 of columns k and kp
				zswap( kp - 1, AP, strideAP, offsetAP + ( ( kc - 1 ) * strideAP ), AP, strideAP, offsetAP + ( ( kpc - 1 ) * strideAP ) );

				// Swap elements between rows kp+1..k-1 (NO conjugation)
				kx = kpc + kp - 1;
				for ( j = kp + 1; j <= k - 1; j += 1 ) {
					kx += j - 1;
					p = oAP + ( ( kc + j - 2 ) * sap );
					q = oAP + ( ( kx - 1 ) * sap );
					tempR = APv[ p ];
					tempI = APv[ p + 1 ];
					APv[ p ] = APv[ q ];
					APv[ p + 1 ] = APv[ q + 1 ];
					APv[ q ] = tempR;
					APv[ q + 1 ] = tempI;
				}

				// Swap diagonal elements
				p = oAP + ( ( kc + k - 2 ) * sap );
				q = oAP + ( ( kpc + kp - 2 ) * sap );
				tempR = APv[ p ];
				tempI = APv[ p + 1 ];
				APv[ p ] = APv[ q ];
				APv[ p + 1 ] = APv[ q + 1 ];
				APv[ q ] = tempR;
				APv[ q + 1 ] = tempI;

				if ( kstep === 2 ) {
					p = oAP + ( ( kc + k + k - 2 ) * sap );
					q = oAP + ( ( kc + k + kp - 2 ) * sap );
					tempR = APv[ p ];
					tempI = APv[ p + 1 ];
					APv[ p ] = APv[ q ];
					APv[ p + 1 ] = APv[ q + 1 ];
					APv[ q ] = tempR;
					APv[ q + 1 ] = tempI;
				}
			}

			k += kstep;
			kc = kcnext;
		}
	} else {
		// Lower triangle: compute inv(A) from A = L*D*L^T
		npp = ( ( N * ( N + 1 ) / 2 )|0 );
		k = N;
		kc = npp;

		while ( k >= 1 ) {
			kcnext = kc - ( N - k + 2 );

			ip = IPIV[ offsetIPIV + ( ( k - 1 ) * strideIPIV ) ];
			if ( ip >= 0 ) {
				// 1x1 pivot block: invert the diagonal (complex reciprocal)
				p = oAP + ( ( kc - 1 ) * sap );
				cmplx.divTo( APv, p, 1.0, 0.0, APv[ p ], APv[ p + 1 ] );

				if ( k < N ) {
					zcopy( N - k, AP, strideAP, offsetAP + ( kc * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, N - k, NCONE, AP, strideAP, offsetAP + ( ( kc + N - k ) * strideAP ), WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( kc * strideAP ) );
					zdotuAssign( N - k, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( kc * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;
				}
				kstep = 1;
			} else {
				// 2x2 pivot block: invert the 2x2 diagonal block
				// T = AP(kcnext+1) (complex value)
				p = oAP + ( kcnext * sap );
				tR = APv[ p ];
				tI = APv[ p + 1 ];

				// AK = AP(kcnext) / T
				cmplx.divTo( CDIV, 0, APv[ oAP + ( ( kcnext - 1 ) * sap ) ], APv[ oAP + ( ( kcnext - 1 ) * sap ) + 1 ], tR, tI );
				akR = CDIV[ 0 ];
				akI = CDIV[ 1 ];

				// AKP1 = AP(kc) / T
				cmplx.divTo( CDIV, 0, APv[ oAP + ( ( kc - 1 ) * sap ) ], APv[ oAP + ( ( kc - 1 ) * sap ) + 1 ], tR, tI );
				akp1R = CDIV[ 0 ];
				akp1I = CDIV[ 1 ];

				// AKKP1 = AP(kcnext+1) / T: T / T, which need not be exactly 1
				cmplx.divTo( CDIV, 0, APv[ p ], APv[ p + 1 ], tR, tI );
				akkp1R = CDIV[ 0 ];
				akkp1I = CDIV[ 1 ];

				// D = T * (AK*AKP1 - 1)
				mulR = ( ( akR * akp1R ) - ( akI * akp1I ) ) - 1.0;
				mulI = ( akR * akp1I ) + ( akI * akp1R );
				dR = ( tR * mulR ) - ( tI * mulI );
				dI = ( tR * mulI ) + ( tI * mulR );

				// AP(kcnext) = AKP1 / D
				cmplx.divTo( APv, oAP + ( ( kcnext - 1 ) * sap ), akp1R, akp1I, dR, dI );

				// AP(kc) = AK / D
				cmplx.divTo( APv, oAP + ( ( kc - 1 ) * sap ), akR, akI, dR, dI );

				// AP(kcnext+1) = -AKKP1 / D (p still addresses it)
				cmplx.divTo( APv, p, akkp1R, akkp1I, dR, dI );
				APv[ p ] = -APv[ p ];
				APv[ p + 1 ] = -APv[ p + 1 ];

				if ( k < N ) {
					// Process column k
					zcopy( N - k, AP, strideAP, offsetAP + ( kc * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, N - k, NCONE, AP, strideAP, offsetAP + ( ( kc + N - k ) * strideAP ), WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( kc * strideAP ) );

					zdotuAssign( N - k, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( kc * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					p = oAP + ( ( kc - 1 ) * sap );
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;

					// AP(kcnext+1) -= ZDOTU(AP col k, AP col k-1)
					zdotuAssign( N - k, AP, strideAP, offsetAP + ( kc * strideAP ), AP, strideAP, offsetAP + ( ( kcnext + 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					p = oAP + ( kcnext * sap );
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;

					// Process column k-1
					zcopy( N - k, AP, strideAP, offsetAP + ( ( kcnext + 1 ) * strideAP ), WORK, strideWork, offsetWork );
					zspmv( uplo, N - k, NCONE, AP, strideAP, offsetAP + ( ( kc + N - k ) * strideAP ), WORK, strideWork, offsetWork, CZERO, AP, strideAP, offsetAP + ( ( kcnext + 1 ) * strideAP ) );

					zdotuAssign( N - k, WORK, strideWork, offsetWork, AP, strideAP, offsetAP + ( ( kcnext + 1 ) * strideAP ), DOT, 0 );
					dotuR = DOT[ 0 ];
					dotuI = DOT[ 1 ];
					p = oAP + ( ( kcnext - 1 ) * sap );
					APv[ p ] -= dotuR;
					APv[ p + 1 ] -= dotuI;
				}
				kstep = 2;
				kcnext -= ( N - k + 3 );
			}

			// Interchange rows and columns kp and k (NO conjugation for symmetric)
			kp = ( ip >= 0 ) ? ip + 1 : ( ~ip ) + 1; // 0-based IPIV -> 1-based kp
			if ( kp !== k ) {
				kpc = npp - ( ( ( N - kp + 1 ) * ( N - kp + 2 ) / 2 )|0 ) + 1;

				if ( kp < N ) {
					zswap( N - kp, AP, strideAP, offsetAP + ( ( kc + kp - k ) * strideAP ), AP, strideAP, offsetAP + ( kpc * strideAP ) );
				}

				// Swap elements between rows k+1..kp-1 (NO conjugation)
				kx = kc + kp - k;
				for ( j = k + 1; j <= kp - 1; j += 1 ) {
					kx += N - j + 1;
					p = oAP + ( ( kc + j - k - 1 ) * sap );
					q = oAP + ( ( kx - 1 ) * sap );
					tempR = APv[ p ];
					tempI = APv[ p + 1 ];
					APv[ p ] = APv[ q ];
					APv[ p + 1 ] = APv[ q + 1 ];
					APv[ q ] = tempR;
					APv[ q + 1 ] = tempI;
				}

				// Swap diagonal elements
				p = oAP + ( ( kc - 1 ) * sap );
				q = oAP + ( ( kpc - 1 ) * sap );
				tempR = APv[ p ];
				tempI = APv[ p + 1 ];
				APv[ p ] = APv[ q ];
				APv[ p + 1 ] = APv[ q + 1 ];
				APv[ q ] = tempR;
				APv[ q + 1 ] = tempI;

				if ( kstep === 2 ) {
					p = oAP + ( ( kc - N + k - 2 ) * sap );
					q = oAP + ( ( kc - N + kp - 2 ) * sap );
					tempR = APv[ p ];
					tempI = APv[ p + 1 ];
					APv[ p ] = APv[ q ];
					APv[ p + 1 ] = APv[ q + 1 ];
					APv[ q ] = tempR;
					APv[ q + 1 ] = tempI;
				}
			}

			k -= kstep;
			kc = kcnext;
		}
	}

	return info;
}


// EXPORTS //

export default zsptri;
