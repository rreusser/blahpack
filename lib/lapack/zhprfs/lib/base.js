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

import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zhpmv from '../../../blas/zhpmv/lib/base.js';
import zhptrs from '../../zhptrs/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const CONE = new Complex128( 1.0, 0.0 );
const NEGCONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZHPRFS = new Int32Array( 1 );
const EST_ZHPRFS = new Float64Array( 1 );
const ISAVE_ZHPRFS = new Int32Array( 3 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} cabs1 value
*/
function cabs1( re, im ) {
	return Math.abs( re ) + Math.abs( im );
}


// MAIN //

/**
* Improves the computed solution to a complex Hermitian system of linear
* equations A·X = B where A is stored in packed format, and provides
* error bounds and backward error estimates.
*
* Uses the factorization A = U·D·Uᴴ or A = L·D·Lᴴ computed by zhptrf.
*
* @private
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} AP - original Hermitian N-by-N packed matrix
* @param {integer} strideAP - stride of AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - offset into AP (in complex elements)
* @param {Complex128Array} AFP - factored packed matrix from zhptrf
* @param {integer} strideAFP - stride of AFP (in complex elements)
* @param {NonNegativeInteger} offsetAFP - offset into AFP (in complex elements)
* @param {Int32Array} IPIV - pivot indices from zhptrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - offset for IPIV
* @param {Complex128Array} B - right-hand side matrix
* @param {integer} strideB1 - first stride of B (in complex elements)
* @param {integer} strideB2 - second stride of B (in complex elements)
* @param {NonNegativeInteger} offsetB - offset into B (in complex elements)
* @param {Complex128Array} X - solution matrix (improved on exit)
* @param {integer} strideX1 - first stride of X (in complex elements)
* @param {integer} strideX2 - second stride of X (in complex elements)
* @param {NonNegativeInteger} offsetX - offset into X (in complex elements)
* @param {Float64Array} FERR - output forward error bounds
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - offset for FERR
* @param {Float64Array} BERR - output backward error bounds
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - offset for BERR
* @param {Complex128Array} WORK - caller-owned complex workspace of at least `2*N` elements (two contiguous N-length segments); base.js never allocates
* @param {integer} strideWork - stride for WORK (must be 1; workspace is contiguous)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @param {Float64Array} RWORK - caller-owned real workspace of at least `N` elements; base.js never allocates
* @param {integer} strideRWork - stride for RWORK (must be 1; workspace is contiguous)
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 if successful
*/
function zhprfs( uplo, N, nrhs, AP, strideAP, offsetAP, AFP, strideAFP, offsetAFP, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) { // eslint-disable-line max-len, max-params
	let lstres, mp, rwk, wre, wim, count, xk, re, kk, ik, s, i, j, k, p;

	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + (j * strideFERR) ] = 0.0;
			BERR[ offsetBERR + (j * strideBERR) ] = 0.0;
		}
		return 0;
	}

	const APv = reinterpret( AP, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );

	const sap = strideAP * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const oAP = offsetAP * 2;
	const oB = offsetB * 2;
	const oX = offsetX * 2;

	const nz = N + 1;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Partition the caller-owned workspace; base.js never allocates a
	// problem-sized buffer. WORK holds two contiguous N-length complex
	// segments: WRK = WORK[0:N] (residual / main work vector) and
	// V = WORK[N:2N] (the ZLACN2 sign vector). RWORK holds one N-length real
	// segment (RWK). The caller (wrapper / strided) owns and sizes the buffers.
	const WRK = ( offsetWork === 0 ) ? WORK : WORK.subarray( offsetWork );
	const V = WRK.subarray( N );
	const RWK = ( offsetRWork === 0 ) ? RWORK : RWORK.subarray( offsetRWork );

	// Fixed-size bookkeeping arrays for the ZLACN2 reverse-communication loop.
	const KASE = KASE_ZHPRFS;
	const EST = EST_ZHPRFS;
	const ISAVE = ISAVE_ZHPRFS;
	ISAVE.fill( 0 );

	const Wv = reinterpret( WRK, 0 );

	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		while ( true ) { // eslint-disable-line no-constant-condition
			// Compute residual R = B - A*X
			// Copy B(:,j) into WORK
			zcopy( N, B, strideB1, offsetB + (j * strideB2), WRK, 1, 0 );

			// WORK := -A*X(:,j) + WORK  (i.e. WORK := B(:,j) - A*X(:,j))
			zhpmv( uplo, N, NEGCONE, AP, strideAP, offsetAP, X, strideX1, offsetX + (j * strideX2), CONE, WRK, 1, 0 );

			// Compute componentwise relative backward error

			// RWK[i] = |B(i,j)|
			for ( i = 0; i < N; i++ ) {
				p = oB + (i * sb1) + (j * sb2);
				RWK[ i ] = Math.abs( Bv[ p ] ) + Math.abs( Bv[ p + 1 ] );
			}

			// Add |A|*|X(:,j)| to RWK
			// Packed storage indexing
			kk = 0;
			if ( uplo === 'upper' ) {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					p = oX + (k * sx1) + (j * sx2);
					xk = Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] );
					ik = kk;
					for ( i = 0; i < k; i++ ) {
						p = oAP + (ik * sap);
						re = Math.abs( APv[ p ] ) + Math.abs( APv[ p + 1 ] );
						RWK[ i ] += re * xk;
						p = oX + (i * sx1) + (j * sx2);
						s += re * ( Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] ) );
						ik += 1;
					}
					// Diagonal: real part only for Hermitian
					p = oAP + ((kk + k) * sap);
					RWK[ k ] = ( RWK[ k ] + ( Math.abs( APv[ p ] ) * xk ) ) + s; // Fortran: (w + a) + s
					kk += k + 1;
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					p = oX + (k * sx1) + (j * sx2);
					xk = Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] );

					// Diagonal: real part only for Hermitian
					p = oAP + (kk * sap);
					RWK[ k ] += Math.abs( APv[ p ] ) * xk;
					ik = kk + 1;
					for ( i = k + 1; i < N; i++ ) {
						p = oAP + (ik * sap);
						re = Math.abs( APv[ p ] ) + Math.abs( APv[ p + 1 ] );
						RWK[ i ] += re * xk;
						p = oX + (i * sx1) + (j * sx2);
						s += re * ( Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] ) );
						ik += 1;
					}
					RWK[ k ] += s;
					kk += N - k;
				}
			}

			// Compute BERR
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( RWK[ i ] > safe2 ) {
					s = maxnum( s, cabs1( Wv[ (2 * i) ], Wv[ (2 * i) + 1 ] ) / RWK[ i ] );
				} else {
					s = maxnum( s, ( cabs1( Wv[ (2 * i) ], Wv[ (2 * i) + 1 ] ) + safe1 ) / ( RWK[ i ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + (j * strideBERR) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				// Update solution
				zhptrs( uplo, N, 1, AFP, strideAFP, offsetAFP, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
				zaxpy( N, CONE, WRK, 1, 0, X, strideX1, offsetX + (j * strideX2) );
				lstres = s;
				count += 1;
			} else {
				break;
			}
		}

		// Forward error bound using zlacn2
		for ( i = 0; i < N; i++ ) {
			if ( RWK[ i ] > safe2 ) {
				RWK[ i ] = cabs1( Wv[ (2 * i) ], Wv[ (2 * i) + 1 ] ) + ( nz * EPS * RWK[ i ] );
			} else {
				RWK[ i ] = cabs1( Wv[ (2 * i) ], Wv[ (2 * i) + 1 ] ) + ( nz * EPS * RWK[ i ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		while ( true ) { // eslint-disable-line no-constant-condition
			EST[ 0 ] = FERR[ offsetFERR + (j * strideFERR) ];
			zlacn2( N, V, 1, 0, WRK, 1, 0, EST, KASE, ISAVE, 1, 0 );
			FERR[ offsetFERR + (j * strideFERR) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(A^H) — for Hermitian, inv(A^H) = inv(A)
				zhptrs( uplo, N, 1, AFP, strideAFP, offsetAFP, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
				for ( i = 0; i < N; i++ ) {
					mp = 2 * i;
					rwk = RWK[ i ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
			} else {
				// Multiply by inv(A)*diag(W)
				for ( i = 0; i < N; i++ ) {
					mp = 2 * i;
					rwk = RWK[ i ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				zhptrs( uplo, N, 1, AFP, strideAFP, offsetAFP, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
			}
		}

		// Normalize FERR by max element of X(:,j)
		lstres = 0.0;
		for ( i = 0; i < N; i++ ) {
			p = oX + (i * sx1) + (j * sx2);
			lstres = maxnum( lstres, Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] ) );
		}
		if ( lstres !== 0.0 ) {
			FERR[ offsetFERR + (j * strideFERR) ] /= lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default zhprfs;
