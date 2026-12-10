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

import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
const abs = Math.abs;
import zcopy from '../../../blas/zcopy/lib/base.js';
import zhbmv from '../../../blas/zhbmv/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zpbtrs from '../../zpbtrs/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const ONE = new Complex128( 1.0, 0.0 );
const NEGONE = new Complex128( -1.0, -0.0 ); // the reference's -ONE with ONE = (1, 0): negating gives (-1, -0)
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZPBRFS = new Int32Array( 1 );
const EST_ZPBRFS = new Float64Array( 1 );
const ISAVE_ZPBRFS = new Int32Array( 3 );


// FUNCTIONS //

/**
* CABS1: computes |real(z)| + |imag(z)| from a Float64 view at the given index.
*
* @private
* @param {Float64Array} v - Float64 view of complex array
* @param {integer} idx - index of real part (imag is idx+1)
* @returns {number} CABS1 value
*/
function cabs1At( v, idx ) {
	return abs( v[ idx ] ) + abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Improves the computed solution to a complex system `A * X = B` where `A` is Hermitian positive definite band, and provides error bounds and backward error estimates.
*
* Uses the Cholesky factorization computed by zpbtrf. WORK (2*N complex) and
* RWORK (N real) are passed as workspace arrays.
*
* @private
* @param {MatrixTriangle} uplo - 'upper' if upper Cholesky factor stored, 'lower' if lower
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} kd - number of superdiagonals (or subdiagonals) of A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} AB - original N-by-N Hermitian band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of AB (in complex elements)
* @param {integer} strideAB2 - stride of the second dimension of AB (in complex elements)
* @param {NonNegativeInteger} offsetAB - index offset for AB (in complex elements)
* @param {Complex128Array} AFB - Cholesky-factored band matrix (from zpbtrf)
* @param {integer} strideAFB1 - stride of the first dimension of AFB (in complex elements)
* @param {integer} strideAFB2 - stride of the second dimension of AFB (in complex elements)
* @param {NonNegativeInteger} offsetAFB - index offset for AFB (in complex elements)
* @param {Complex128Array} B - right-hand side matrix
* @param {integer} strideB1 - stride of the first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (in complex elements)
* @param {Complex128Array} X - solution matrix (improved on exit)
* @param {integer} strideX1 - stride of the first dimension of X (in complex elements)
* @param {integer} strideX2 - stride of the second dimension of X (in complex elements)
* @param {NonNegativeInteger} offsetX - index offset for X (in complex elements)
* @param {Float64Array} FERR - output forward error bounds (length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - starting index for FERR
* @param {Float64Array} BERR - output backward error bounds (length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - starting index for BERR
* @param {Complex128Array} WORK - complex workspace array (length >= 2*N)
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @param {Float64Array} RWORK - real workspace array (length >= N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 if successful
*/
function zpbrfs( uplo, N, kd, nrhs, AB, strideAB1, strideAB2, offsetAB, AFB, strideAFB1, strideAFB2, offsetAFB, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) { // eslint-disable-line max-len, max-params
	let lstres, mp, rwk, wre, wim, count, xk, l, s, i, j, k;

	// Quick return if possible
	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = 0.0;
			BERR[ offsetBERR + ( j * strideBERR ) ] = 0.0;
		}
		return 0;
	}

	const upper = ( uplo === 'upper' );

	// NZ = maximum number of nonzero elements in each row of A, plus 1
	const nz = Math.min( N + 1, ( 2 * kd ) + 2 );
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Reinterpret complex arrays as Float64 views for element access
	const ABv = reinterpret( AB, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );
	const Wv = reinterpret( WORK, 0 );

	// Float64 strides (complex stride * 2)
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const sw = strideWork * 2;

	const KASE = KASE_ZPBRFS;
	const EST = EST_ZPBRFS;
	const ISAVE = ISAVE_ZPBRFS;
	ISAVE.fill( 0 );

	// Do for each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		// Loop until stopping criterion is satisfied
		while ( true ) { // eslint-disable-line no-constant-condition
			// Compute residual R = B - A * X
			// Copy B(:,j) into WORK(0:N-1)
			zcopy( N, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, offsetWork );

			// WORK(0:N-1) = B(:,j) - A * X(:,j)
			zhbmv( uplo, N, kd, NEGONE, AB, strideAB1, strideAB2, offsetAB, X, strideX1, offsetX + ( j * strideX2 ), ONE, WORK, strideWork, offsetWork );

			// Compute componentwise relative backward error: RWORK(i) = CABS1( B(i,j) )
			for ( i = 0; i < N; i++ ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1At( Bv, ( offsetB * 2 ) + ( i * sb1 ) + ( j * sb2 ) );
			}

			// Compute abs(A)*abs(X) + abs(B), exploiting band Hermitian structure
			if ( upper ) {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					xk = cabs1At( Xv, ( offsetX * 2 ) + ( k * sx1 ) + ( j * sx2 ) );
					l = kd - k; // L = KD + 1 - K (0-based: kd - k)

					// Upper triangle: rows max(0, k-kd)..k-1
					for ( i = Math.max( 0, k - kd ); i < k; i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1At( ABv, ( offsetAB * 2 ) + ( ( l + i ) * sa1 ) + ( k * sa2 ) ) * xk;
						s += cabs1At( ABv, ( offsetAB * 2 ) + ( ( l + i ) * sa1 ) + ( k * sa2 ) ) * cabs1At( Xv, ( offsetX * 2 ) + ( i * sx1 ) + ( j * sx2 ) );
					}
					// Diagonal element: for Hermitian, use abs(real part) only
					RWORK[ offsetRWork + ( k * strideRWork ) ] = ( RWORK[ offsetRWork + ( k * strideRWork ) ] + ( abs( ABv[ ( offsetAB * 2 ) + ( kd * sa1 ) + ( k * sa2 ) ] ) * xk ) ) + s; // Fortran: (y + a) + b
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					xk = cabs1At( Xv, ( offsetX * 2 ) + ( k * sx1 ) + ( j * sx2 ) );

					// Diagonal element: for Hermitian, use abs(real part) only
					RWORK[ offsetRWork + ( k * strideRWork ) ] += abs( ABv[ ( offsetAB * 2 ) + ( k * sa2 ) ] ) * xk;
					l = -k; // L = 1 - K (0-based: -k)

					// Lower triangle: rows k+1..min(N-1, k+kd)
					for ( i = k + 1; i < Math.min( N, k + kd + 1 ); i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1At( ABv, ( offsetAB * 2 ) + ( ( l + i ) * sa1 ) + ( k * sa2 ) ) * xk;
						s += cabs1At( ABv, ( offsetAB * 2 ) + ( ( l + i ) * sa1 ) + ( k * sa2 ) ) * cabs1At( Xv, ( offsetX * 2 ) + ( i * sx1 ) + ( j * sx2 ) );
					}
					RWORK[ offsetRWork + ( k * strideRWork ) ] += s;
				}
			}

			// Compute BERR(j)
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
					s = maxnum( s, cabs1At( Wv, ( offsetWork * 2 ) + ( i * sw ) ) / RWORK[ offsetRWork + ( i * strideRWork ) ] );
				} else {
					s = maxnum( s, ( cabs1At( Wv, ( offsetWork * 2 ) + ( i * sw ) ) + safe1 ) / ( RWORK[ offsetRWork + ( i * strideRWork ) ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + ( j * strideBERR ) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				// Solve A * dx = R using the Cholesky factorization
				zpbtrs( uplo, N, kd, 1, AFB, strideAFB1, strideAFB2, offsetAFB, WORK, strideWork, N * strideWork, offsetWork );

				// X(:,j) += dx
				zaxpy( N, ONE, WORK, strideWork, offsetWork, X, strideX1, offsetX + ( j * strideX2 ) );

				lstres = s;
				count += 1;
			} else {
				break;
			}
		}

		// Bound error from formula: use ZLACN2 to estimate ||inv(A)*diag(W)||

		// Set up RWORK(i) for scaling
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1At( Wv, ( offsetWork * 2 ) + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] );
			} else {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1At( Wv, ( offsetWork * 2 ) + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		// zlacn2 reverse communication loop
		while ( true ) { // eslint-disable-line no-constant-condition
			EST[ 0 ] = FERR[ offsetFERR + ( j * strideFERR ) ];
			zlacn2( N, WORK, strideWork, offsetWork + ( N * strideWork ), WORK, strideWork, offsetWork, EST, KASE, ISAVE, 1, 0 );
			FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(A^H)
				// Since A is Hermitian, A^H = A, so just solve A*z = x
				zpbtrs( uplo, N, kd, 1, AFB, strideAFB1, strideAFB2, offsetAFB, WORK, strideWork, N * strideWork, offsetWork );
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i) — scale complex by real
					mp = ( offsetWork * 2 ) + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
			} else {
				// Multiply by inv(A)*diag(W)
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i) — scale complex by real
					mp = ( offsetWork * 2 ) + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				zpbtrs( uplo, N, kd, 1, AFB, strideAFB1, strideAFB2, offsetAFB, WORK, strideWork, N * strideWork, offsetWork );
			}
		}

		// Normalize error
		lstres = 0.0;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, cabs1At( Xv, ( offsetX * 2 ) + ( i * sx1 ) + ( j * sx2 ) ) );
		}
		if ( lstres !== 0.0 ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] /= lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default zpbrfs;
