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
const abs = Math.abs;
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import ztpmv from '../../../blas/ztpmv/lib/base.js';
import ztpsv from '../../../blas/ztpsv/lib/base.js';
import zlacn2 from './../../zlacn2/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
// the reference's -ONE, ONE = (1, 0) complex: negating it gives (-1, -0)
const MONE = new Complex128( -1.0, -0.0 );
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZTPRFS = new Int32Array( 1 );
const ISAVE_ZTPRFS = new Int32Array( 3 );
const EST_ZTPRFS = new Float64Array( 1 );


// FUNCTIONS //

/**
* Computes CABS1: |Re(z)| + |Im(z)|.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} result
*/
function cabs1( re, im ) {
	return abs( re ) + abs( im );
}


// MAIN //

/**
* Provides error bounds and backward error estimates for the solution to a system of linear equations with a packed complex triangular coefficient matrix.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'conjugate-transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Complex128Array} AP - packed triangular matrix A, length N*(N+1)/2
* @param {integer} strideAP - stride length for `AP` (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (in complex elements)
* @param {Complex128Array} B - right-hand side matrix B, shape [N, nrhs]
* @param {integer} strideB1 - stride of the first dimension of `B` (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (in complex elements)
* @param {Complex128Array} X - solution matrix X, shape [N, nrhs]
* @param {integer} strideX1 - stride of the first dimension of `X` (in complex elements)
* @param {integer} strideX2 - stride of the second dimension of `X` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `X` (in complex elements)
* @param {Float64Array} FERR - output array of length nrhs for forward error bounds
* @param {integer} strideFERR - stride length for `FERR`
* @param {NonNegativeInteger} offsetFERR - starting index for `FERR`
* @param {Float64Array} BERR - output array of length nrhs for backward errors
* @param {integer} strideBERR - stride length for `BERR`
* @param {NonNegativeInteger} offsetBERR - starting index for `BERR`
* @param {Complex128Array} WORK - workspace array of length 2*N (complex)
* @param {integer} strideWork - stride length for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @param {Float64Array} RWORK - real workspace array of length N
* @param {integer} strideRWork - stride length for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @returns {integer} status code (0 = success)
*/
function ztprfs( uplo, trans, diag, N, nrhs, AP, strideAP, offsetAP, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let lstres, mp, rwk, wre, wim, kc, xk, s, i, j, k;
	/** @type {TransposeOperation} */
	let transnLong;
	/** @type {TransposeOperation} */
	let transtLong;

	// Decode parameters
	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	// Quick return if possible
	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = ZERO;
			BERR[ offsetBERR + ( j * strideBERR ) ] = ZERO;
		}
		return 0;
	}

	// Set transpose types for condition estimation
	if ( notran ) {
		transnLong = 'no-transpose';
		transtLong = 'conjugate-transpose';
	} else {
		transnLong = 'conjugate-transpose';
		transtLong = 'no-transpose';
	}

	// NZ = maximum number of nonzero entries in each row of A, plus 1
	const nz = N + 1;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Reinterpret complex arrays as Float64 views for element access
	const APv = reinterpret( AP, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );
	const Wv = reinterpret( WORK, 0 );

	// Real workspace offset
	const ow = offsetRWork;

	// Allocate state arrays for zlacn2
	const KASE = KASE_ZTPRFS;
	const ISAVE = ISAVE_ZTPRFS;
	const EST = EST_ZTPRFS;

	// Loop over each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		// Compute residual: WORK(0..N-1) = A*X(:,j) - B(:,j)

		// Copy X(:,j) into WORK(0..N-1) (complex copy)
		zcopy( N, X, strideX1, offsetX + ( j * strideX2 ), WORK, strideWork, offsetWork );

		// Multiply: WORK(0..N-1) = op(A) * WORK(0..N-1)
		ztpmv( uplo, trans, diag, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork );

		// Subtract B(:,j): WORK(0..N-1) -= B(:,j)
		zaxpy( N, MONE, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, offsetWork );

		// Compute componentwise bound in RWORK: RWORK(i) = CABS1(B(i,j)) initially
		for ( i = 0; i < N; i++ ) {
			RWORK[ ow + ( i * strideRWork ) ] = cabs1( Bv[ ( ( offsetB + ( i * strideB1 ) + ( j * strideB2 ) ) * 2 ) ], Bv[ ( ( offsetB + ( i * strideB1 ) + ( j * strideB2 ) ) * 2 ) + 1 ] );
		}

		if ( notran ) {
			// Compute |A|*|X(:,j)|
			if ( upper ) {
				kc = 0;
				if ( nounit ) {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
						for ( i = 0; i <= k; i++ ) {
							RWORK[ ow + ( i * strideRWork ) ] += cabs1( APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) + 1 ] ) * xk; // eslint-disable-line no-mixed-operators
						}
						kc += k + 1;
					}
				} else {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
						for ( i = 0; i < k; i++ ) {
							RWORK[ ow + ( i * strideRWork ) ] += cabs1( APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) + 1 ] ) * xk; // eslint-disable-line no-mixed-operators
						}
						RWORK[ ow + ( k * strideRWork ) ] += xk;
						kc += k + 1;
					}
				}
			} else {
				// Lower
				kc = 0;
				if ( nounit ) {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
						for ( i = k; i < N; i++ ) {
							RWORK[ ow + ( i * strideRWork ) ] += cabs1( APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) + 1 ] ) * xk; // eslint-disable-line no-mixed-operators
						}
						kc += N - k;
					}
				} else {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
						for ( i = k + 1; i < N; i++ ) {
							RWORK[ ow + ( i * strideRWork ) ] += cabs1( APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) + 1 ] ) * xk; // eslint-disable-line no-mixed-operators
						}
						RWORK[ ow + ( k * strideRWork ) ] += xk;
						kc += N - k;
					}
				}
			}
		} else if ( upper ) {
			// Conjugate-transpose: compute |A**H|*|X(:,j)|, upper
			kc = 0;
			if ( nounit ) {
				for ( k = 0; k < N; k++ ) {
					s = ZERO;
					for ( i = 0; i <= k; i++ ) {
						s += cabs1( APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) + 1 ] ) * cabs1( Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] ); // eslint-disable-line no-mixed-operators
					}
					RWORK[ ow + ( k * strideRWork ) ] += s;
					kc += k + 1;
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
					for ( i = 0; i < k; i++ ) {
						s += cabs1( APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i ) * strideAP ) ) * 2 ) + 1 ] ) * cabs1( Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] ); // eslint-disable-line no-mixed-operators
					}
					RWORK[ ow + ( k * strideRWork ) ] += s;
					kc += k + 1;
				}
			}
		} else {
			// Conjugate-transpose, lower
			kc = 0;
			if ( nounit ) {
				for ( k = 0; k < N; k++ ) {
					s = ZERO;
					for ( i = k; i < N; i++ ) {
						s += cabs1( APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) + 1 ] ) * cabs1( Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] ); // eslint-disable-line no-mixed-operators
					}
					RWORK[ ow + ( k * strideRWork ) ] += s;
					kc += N - k;
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = cabs1( Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( k * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] );
					for ( i = k + 1; i < N; i++ ) {
						s += cabs1( APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) ], APv[ ( ( offsetAP + ( ( kc + i - k ) * strideAP ) ) * 2 ) + 1 ] ) * cabs1( Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] ); // eslint-disable-line no-mixed-operators
					}
					RWORK[ ow + ( k * strideRWork ) ] += s;
					kc += N - k;
				}
			}
		}

		// Compute componentwise relative backward error: BERR(j)
		s = ZERO;
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ ow + ( i * strideRWork ) ] > safe2 ) {
				s = maxnum( s, cabs1( Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) ], Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) + 1 ] ) / RWORK[ ow + ( i * strideRWork ) ] );
			} else {
				s = maxnum( s, ( cabs1( Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) ], Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) + 1 ] ) + safe1 ) / ( RWORK[ ow + ( i * strideRWork ) ] + safe1 ) );
			}
		}
		BERR[ offsetBERR + ( j * strideBERR ) ] = s;

		// Estimate forward error bound using zlacn2

		// Set up the right-hand side for the condition estimator
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ ow + ( i * strideRWork ) ] > safe2 ) {
				RWORK[ ow + ( i * strideRWork ) ] = cabs1( Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) ], Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) + 1 ] ) + ( nz * EPS * RWORK[ ow + ( i * strideRWork ) ] );
			} else {
				RWORK[ ow + ( i * strideRWork ) ] = cabs1( Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) ], Wv[ ( ( offsetWork + ( i * strideWork ) ) * 2 ) + 1 ] ) + ( nz * EPS * RWORK[ ow + ( i * strideRWork ) ] ) + safe1;
			}
		}

		// Reverse communication loop for condition estimation
		KASE[ 0 ] = 0;
		EST[ 0 ] = 0.0;
		ISAVE[ 0 ] = 0;
		ISAVE[ 1 ] = 0;
		ISAVE[ 2 ] = 0;
		while ( true ) { // eslint-disable-line no-constant-condition
			// zlacn2(N, V, strideV, offsetV, X, strideX, offsetX, EST, KASE, ISAVE, strideISAVE, offsetISAVE)
			// V = WORK(N..2N-1), X = WORK(0..N-1) in complex elements
			zlacn2( N, WORK, strideWork, offsetWork + ( N * strideWork ), WORK, strideWork, offsetWork, EST, KASE, ISAVE, 1, 0 );
			if ( KASE[ 0 ] === 0 ) {
				break;
			}
			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(op(A)**H): solve op(A)**H * x = work(0..N-1)
				ztpsv( uplo, transtLong, diag, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork );

				// Scale by RWORK: WORK(i) = RWORK(i) * WORK(i)
				for ( i = 0; i < N; i++ ) {
					mp = ( ( offsetWork + ( i * strideWork ) ) * 2 );
					rwk = RWORK[ ow + ( i * strideRWork ) ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
			} else {
				// KASE === 2: scale then solve
				for ( i = 0; i < N; i++ ) {
					mp = ( ( offsetWork + ( i * strideWork ) ) * 2 );
					rwk = RWORK[ ow + ( i * strideRWork ) ];
					wre = Wv[ mp ];
					wim = Wv[ mp + 1 ];
					Wv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					Wv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				// Solve op(A) * x = work(0..N-1)
				ztpsv( uplo, transnLong, diag, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork );
			}
		}

		// Copy EST result to FERR(j) and normalize by max element of X(:,j)
		FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];
		lstres = ZERO;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, cabs1( Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) ], Xv[ ( ( offsetX + ( i * strideX1 ) + ( j * strideX2 ) ) * 2 ) + 1 ] ) );
		}
		if ( lstres !== ZERO ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] /= lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default ztprfs;
