/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zgetrs from '../../zgetrs/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );
const CONE = new Complex128( 1.0, 0.0 );
const CNEGONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZGERFS = new Int32Array( 1 );
const EST_ZGERFS = new Float64Array( 1 );
const ISAVE_ZGERFS = new Int32Array( 3 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {Float64Array} v - Float64 view of complex array
* @param {integer} idx - index of real part in Float64 view
* @returns {number} CABS1 value
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Improves the computed solution to a complex system of linear equations and
* provides error bounds and backward error estimates for the solution.
*
* Uses the LU factorization computed by zgetrf. WORK and RWORK are provided
* by the caller.
*
* IPIV must contain 0-based pivot indices (as produced by zgetrf).
*
* For TRANS:
*   'no-transpose' - A · X = B
*   'transpose' - Aᵀ · X = B
*   'conjugate-transpose' - Aᴴ · X = B
*
* Note: In zgerfs, when NOTRAN, the transposed solve uses 'conjugate-transpose'
* (A^H), not 'transpose' (A^T), because the forward error bound estimation
* requires the adjoint for complex matrices.
*
* @private
* @param {TransposeOperation} trans - specifies the form of the system
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} A - original N-by-N complex matrix
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (complex elements)
* @param {Complex128Array} AF - LU-factored N-by-N complex matrix (from zgetrf)
* @param {integer} strideAF1 - stride of the first dimension of AF (complex elements)
* @param {integer} strideAF2 - stride of the second dimension of AF (complex elements)
* @param {NonNegativeInteger} offsetAF - index offset for AF (complex elements)
* @param {Int32Array} IPIV - pivot indices from zgetrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - index offset for IPIV
* @param {Complex128Array} B - right-hand side matrix
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (complex elements)
* @param {Complex128Array} X - solution matrix (improved on exit)
* @param {integer} strideX1 - stride of the first dimension of X (complex elements)
* @param {integer} strideX2 - stride of the second dimension of X (complex elements)
* @param {NonNegativeInteger} offsetX - index offset for X (complex elements)
* @param {Float64Array} FERR - output forward error bounds (length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - index offset for FERR
* @param {Float64Array} BERR - output backward error bounds (length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - index offset for BERR
* @param {Complex128Array} WORK - workspace of length >= 2*N complex elements
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - index offset for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace of length >= N
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - index offset for RWORK
* @returns {integer} info - 0 if successful
*/
function zgerfs( trans, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let lstres, mp, rwk, wre, wim, count, xk, s, i, j, k;
	/** @type {TransposeOperation} */
	let transn;
	/** @type {TransposeOperation} */
	let transt;

	// Quick return if possible
	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = 0.0;
			BERR[ offsetBERR + ( j * strideBERR ) ] = 0.0;
		}
		return 0;
	}

	const notran = ( trans === 'no-transpose' );
	if ( notran ) {
		transn = 'no-transpose';
		transt = 'conjugate-transpose';
	} else {
		transn = 'conjugate-transpose';
		transt = 'no-transpose';
	}

	// NZ = maximum number of nonzero elements in each row of A, plus 1
	const nz = N + 1;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Get Float64 views for element access
	const WORKv = reinterpret( WORK, 0 );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );

	// Double-based strides and offsets
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const sw = strideWork * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oX = offsetX * 2;
	const oW = offsetWork * 2;

	// Allocate state arrays for zlacn2
	const KASE = KASE_ZGERFS;
	const EST = EST_ZGERFS;
	const ISAVE = ISAVE_ZGERFS;
	ISAVE.fill( 0 );

	// Do for each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		// Loop until stopping criterion is satisfied
		while ( true ) {
			// Compute residual R = B - op(A) * X
			// Copy B(:,j) into WORK(0:N-1)
			zcopy( N, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, offsetWork );

			// WORK(0:N-1) = B(:,j) - op(A) * X(:,j)
			zgemv( trans, N, N, CNEGONE, A, strideA1, strideA2, offsetA, X, strideX1, offsetX + ( j * strideX2 ), CONE, WORK, strideWork, offsetWork );

			// Compute componentwise relative backward error

			// RWORK(0:N-1) = CABS1(B(:,j))
			for ( i = 0; i < N; i++ ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( Bv, oB + ( i * sb1 ) + ( j * sb2 ) );
			}

			// Compute |op(A)|*|X| + |B|
			if ( notran ) {
				for ( k = 0; k < N; k++ ) {
					xk = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
					for ( i = 0; i < N; i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1( Av, oA + ( i * sa1 ) + ( k * sa2 ) ) * xk;
					}
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					for ( i = 0; i < N; i++ ) {
						s += cabs1( Av, oA + ( i * sa1 ) + ( k * sa2 ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) );
					}
					RWORK[ offsetRWork + ( k * strideRWork ) ] += s;
				}
			}

			// Compute BERR(j)
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
					s = maxnum( s, cabs1( WORKv, oW + ( i * sw ) ) / RWORK[ offsetRWork + ( i * strideRWork ) ] );
				} else {
					s = maxnum( s, ( cabs1( WORKv, oW + ( i * sw ) ) + safe1 ) / ( RWORK[ offsetRWork + ( i * strideRWork ) ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + ( j * strideBERR ) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				// Update solution and try again
				// Solve op(A) * dx = R using the LU factorization
				zgetrs( trans, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, strideWork * N, offsetWork );

				// X(:,j) += dx
				zaxpy( N, CONE, WORK, strideWork, offsetWork, X, strideX1, offsetX + ( j * strideX2 ) );

				lstres = s;
				count += 1;
			} else {
				break;
			}
		}

		// Bound error from formula using zlacn2 to estimate the infinity-norm
		// Of inv(op(A)) * diag(W)

		// Set up RWORK(0:N-1) for the error bound estimation
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] );
			} else {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		// zlacn2 reverse communication loop
		while ( true ) {
			EST[ 0 ] = FERR[ offsetFERR + ( j * strideFERR ) ];
			zlacn2( N, WORK, strideWork, offsetWork + ( N * strideWork ), // V = WORK(N:2N-1)
				WORK, strideWork, offsetWork,                       // X = WORK(0:N-1)
				EST, KASE, ISAVE, 1, 0);
			FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(op(A)**H)
				zgetrs( transt, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, strideWork * N, offsetWork );
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i) -- real scalar times complex
					mp = oW + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = WORKv[ mp ];
					wim = WORKv[ mp + 1 ];
					WORKv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					WORKv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
			} else {
				// Multiply by inv(op(A))*diag(W)
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i) -- real scalar times complex
					mp = oW + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = WORKv[ mp ];
					wim = WORKv[ mp + 1 ];
					WORKv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					WORKv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				zgetrs( transn, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, strideWork * N, offsetWork );
			}
		}

		// Normalize error
		lstres = 0.0;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) ) );
		}
		if ( lstres !== 0.0 ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = FERR[ offsetFERR + ( j * strideFERR ) ] / lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default zgerfs;
