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
import zhemv from '../../../blas/zhemv/lib/base.js';
import zhetrs from '../../zhetrs/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const CONE = new Complex128( 1.0, 0.0 );
const NEGCONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZHERFS = new Int32Array( 1 );
const EST_ZHERFS = new Float64Array( 1 );
const ISAVE_ZHERFS = new Int32Array( 3 );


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
* equations and provides error bounds and backward error estimates.
*
* Uses the factorization A = U·D·Uᴴ or A = L·D·Lᴴ computed by zhetrf.
*
* NOTE: HERMITIAN (not symmetric). Uses conjugate transpose.
*
* @private
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} A - original Hermitian N-by-N matrix
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Complex128Array} AF - factored matrix from zhetrf
* @param {integer} strideAF1 - first stride of AF
* @param {integer} strideAF2 - second stride of AF
* @param {NonNegativeInteger} offsetAF - offset into AF
* @param {Int32Array} IPIV - pivot indices from zhetrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - offset for IPIV
* @param {Complex128Array} B - right-hand side matrix
* @param {integer} strideB1 - first stride of B
* @param {integer} strideB2 - second stride of B
* @param {NonNegativeInteger} offsetB - offset into B
* @param {Complex128Array} X - solution matrix (improved on exit)
* @param {integer} strideX1 - first stride of X
* @param {integer} strideX2 - second stride of X
* @param {NonNegativeInteger} offsetX - offset into X
* @param {Float64Array} FERR - output forward error bounds
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - offset for FERR
* @param {Float64Array} BERR - output backward error bounds
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - offset for BERR
* @param {Complex128Array} WORK - caller-owned complex workspace of at least `2*N` elements from `offsetWork` (partitioned into two contiguous N-length segments: the residual/solution vector and the ZLACN2 work vector); base.js never allocates
* @param {integer} strideWork - stride for WORK (must be 1; workspace is contiguous)
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Float64Array} RWORK - caller-owned real workspace of at least `N` elements from `offsetRWork`; base.js never allocates
* @param {integer} strideRWork - stride for RWORK (must be 1; workspace is contiguous)
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 if successful
*/
function zherfs( uplo, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) { // eslint-disable-line no-unused-vars
	let lstres, mp, rwk, wre, wim, count, xk, re, s, i, j, k, p;

	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + (j * strideFERR) ] = 0.0;
			BERR[ offsetBERR + (j * strideBERR) ] = 0.0;
		}
		return 0;
	}

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oX = offsetX * 2;

	const nz = N + 1;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Partition the caller-owned workspace. WORK holds two contiguous
	// N-length complex segments: WRK = WORK(0:N) is the residual/solution
	// vector (X for ZLACN2), and V = WORK(N:2N) is the ZLACN2 work vector.
	// RWK = RWORK(0:N) is the real workspace. base.js never allocates — the
	// caller (wrapper/ndarray) owns and sizes the buffers.
	const WRK = WORK.subarray( offsetWork, offsetWork + N );
	const V = WORK.subarray( offsetWork + N, offsetWork + ( 2 * N ) );
	const RWK = ( offsetRWork === 0 ) ? RWORK : RWORK.subarray( offsetRWork );

	// Fixed-size bookkeeping arrays for the ZLACN2 reverse-communication loop.
	const KASE = KASE_ZHERFS;
	const EST = EST_ZHERFS;
	const ISAVE = ISAVE_ZHERFS;
	ISAVE.fill( 0 );

	const Wv = reinterpret( WRK, 0 );

	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		while ( true ) { // eslint-disable-line no-constant-condition
			// Compute residual R = B - A*X
			// Zhemv computes y := alpha*A*x + beta*y (Hermitian)
			zcopy( N, B, strideB1, offsetB + (j * strideB2), WRK, 1, 0 );
			zhemv( uplo, N, NEGCONE, A, strideA1, strideA2, offsetA, X, strideX1, offsetX + (j * strideX2), CONE, WRK, 1, 0 );

			// Compute componentwise relative backward error
			for ( i = 0; i < N; i++ ) {
				p = oB + (i * sb1) + (j * sb2);
				RWK[ i ] = Math.abs( Bv[ p ] ) + Math.abs( Bv[ p + 1 ] );
			}

			// Compute |A|*|X| + |B|
			// For Hermitian: diagonal is real, off-diag uses CABS1
			if ( uplo === 'upper' ) {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					p = oX + (k * sx1) + (j * sx2);
					xk = Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] );
					for ( i = 0; i < k; i++ ) {
						p = oA + (i * sa1) + (k * sa2);
						re = Math.abs( Av[ p ] ) + Math.abs( Av[ p + 1 ] );
						RWK[ i ] += re * xk;
						p = oX + (i * sx1) + (j * sx2);
						s += re * ( Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] ) );
					}
					// Diagonal: A(k,k) is real for Hermitian, use abs(real(A(k,k)))
					p = oA + (k * sa1) + (k * sa2);
					RWK[ k ] = ( RWK[ k ] + ( Math.abs( Av[ p ] ) * xk ) ) + s; // Fortran: (w + a) + s
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					p = oX + (k * sx1) + (j * sx2);
					xk = Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] );

					// Diagonal: real
					p = oA + (k * sa1) + (k * sa2);
					RWK[ k ] += Math.abs( Av[ p ] ) * xk;
					for ( i = k + 1; i < N; i++ ) {
						p = oA + (i * sa1) + (k * sa2);
						re = Math.abs( Av[ p ] ) + Math.abs( Av[ p + 1 ] );
						RWK[ i ] += re * xk;
						p = oX + (i * sx1) + (j * sx2);
						s += re * ( Math.abs( Xv[ p ] ) + Math.abs( Xv[ p + 1 ] ) );
					}
					RWK[ k ] += s;
				}
			}

			// Compute BERR
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( RWK[ i ] > safe2 ) {
					s = maxnum( s, cabs1( Wv[ 2 * i ], Wv[ 2 * i + 1 ] ) / RWK[ i ] );
				} else {
					s = maxnum( s, ( cabs1( Wv[ 2 * i ], Wv[ 2 * i + 1 ] ) + safe1 ) / ( RWK[ i ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + (j * strideBERR) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				zhetrs( uplo, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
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
				RWK[ i ] = cabs1( Wv[ 2 * i ], Wv[ 2 * i + 1 ] ) + ( nz * EPS * RWK[ i ] );
			} else {
				RWK[ i ] = cabs1( Wv[ 2 * i ], Wv[ 2 * i + 1 ] ) + ( nz * EPS * RWK[ i ] ) + safe1;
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
				zhetrs( uplo, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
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
				zhetrs( uplo, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WRK, 1, N, 0 );
			}
		}

		// Normalize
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

export default zherfs;
