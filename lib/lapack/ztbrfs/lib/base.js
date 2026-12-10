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

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import ztbmv from '../../../blas/ztbmv/lib/base.js';
import ztbsv from '../../../blas/ztbsv/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );
// the reference's -ONE, ONE = (1, 0) complex: negating it gives (-1, -0)
const CNEGONE = new Complex128( -1.0, -0.0 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZTBRFS = new Int32Array( 1 );
const EST_ZTBRFS = new Float64Array( 1 );
const ISAVE_ZTBRFS = new Int32Array( 3 );


// FUNCTIONS //

/**
* Computes CABS1 value: |re(z)| + |im(z)|.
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
* Provides error bounds and backward error estimates for the solution to a system of linear equations with a complex triangular band coefficient matrix.
*
* The solution matrix X must be computed by ztbtrs or some other means before entering this routine. This routine does not do iterative refinement because doing so cannot improve the backward error.
*
* For TRANS: `no-transpose` solves `A * X = B`, `transpose` solves `A^T * X = B`, `conjugate-transpose` solves `A^H * X = B`.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether A is upper or lower triangular
* @param {TransposeOperation} trans - specifies the form of the system of equations
* @param {DiagonalType} diag - specifies whether A is unit triangular
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} kd - number of super/sub-diagonals of A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} AB - triangular band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of AB (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of AB (complex elements)
* @param {NonNegativeInteger} offsetAB - index offset for AB (complex elements)
* @param {Complex128Array} B - right-hand side matrix
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (complex elements)
* @param {Complex128Array} X - solution matrix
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
function ztbrfs( uplo, trans, diag, N, kd, nrhs, AB, strideAB1, strideAB2, offsetAB, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let lstres, mp, rwk, wre, wim, imax, xk, s, i, j, k;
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

	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	if ( notran ) {
		transn = 'no-transpose';
		transt = 'conjugate-transpose';
	} else {
		transn = 'conjugate-transpose';
		transt = 'no-transpose';
	}

	// NZ = maximum number of nonzero elements in each row of A, plus 1
	const nz = kd + 2;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Get Float64 views for element access
	const WORKv = reinterpret( WORK, 0 );
	const ABv = reinterpret( AB, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );

	// Double-based strides and offsets
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const sw = strideWork * 2;
	const oAB = offsetAB * 2;
	const oB = offsetB * 2;
	const oX = offsetX * 2;
	const oW = offsetWork * 2;

	// Allocate state arrays for zlacn2
	const KASE = KASE_ZTBRFS;
	const EST = EST_ZTBRFS;
	const ISAVE = ISAVE_ZTBRFS;
	ISAVE.fill( 0 );

	// Process each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		// Compute residual R = B - op(A) * X by first copying X(:,j) into WORK(0:N-1)...
		zcopy( N, X, strideX1, offsetX + ( j * strideX2 ), WORK, strideWork, offsetWork );

		// Compute WORK = op(A) * X(:,j) via ztbmv...
		ztbmv( uplo, trans, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork );

		// Subtract B(:,j) so WORK = op(A)*X - B...
		zaxpy( N, CNEGONE, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, offsetWork );

		// Initialize RWORK(i) = CABS1(B(i,j)) for backward error computation
		for ( i = 0; i < N; i++ ) {
			RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( Bv, oB + ( i * sb1 ) + ( j * sb2 ) );
		}

		if ( notran ) {
			// Compute abs(A)*abs(X) + abs(B)
			if ( upper ) {
				if ( nounit ) {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
						imax = k;
						for ( i = Math.max( 0, k - kd ); i <= imax; i++ ) {
							RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1( ABv, oAB + ( ( kd + i - k ) * sa1 ) + ( k * sa2 ) ) * xk;
						}
					}
				} else {
					for ( k = 0; k < N; k++ ) {
						xk = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
						for ( i = Math.max( 0, k - kd ); i <= k - 1; i++ ) {
							RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1( ABv, oAB + ( ( kd + i - k ) * sa1 ) + ( k * sa2 ) ) * xk;
						}
						RWORK[ offsetRWork + ( k * strideRWork ) ] += xk;
					}
				}
			} else if ( nounit ) {
				for ( k = 0; k < N; k++ ) {
					xk = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
					imax = Math.min( N - 1, k + kd );
					for ( i = k; i <= imax; i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1( ABv, oAB + ( ( i - k ) * sa1 ) + ( k * sa2 ) ) * xk;
					}
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					xk = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
					imax = Math.min( N - 1, k + kd );
					for ( i = k + 1; i <= imax; i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] += cabs1( ABv, oAB + ( ( i - k ) * sa1 ) + ( k * sa2 ) ) * xk;
					}
					RWORK[ offsetRWork + ( k * strideRWork ) ] += xk;
				}
			}
		} else if ( upper ) {
			// Compute abs(A**H)*abs(X) + abs(B) for upper triangular
			if ( nounit ) {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					for ( i = Math.max( 0, k - kd ); i <= k; i++ ) {
						s += cabs1( ABv, oAB + ( ( kd + i - k ) * sa1 ) + ( k * sa2 ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) );
					}
					RWORK[ offsetRWork + ( k * strideRWork ) ] += s;
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
					for ( i = Math.max( 0, k - kd ); i <= k - 1; i++ ) {
						s += cabs1( ABv, oAB + ( ( kd + i - k ) * sa1 ) + ( k * sa2 ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) );
					}
					RWORK[ offsetRWork + ( k * strideRWork ) ] += s;
				}
			}
		} else if ( nounit ) {
			// Compute abs(A**H)*abs(X) + abs(B) for lower non-unit
			for ( k = 0; k < N; k++ ) {
				s = 0.0;
				imax = Math.min( N - 1, k + kd );
				for ( i = k; i <= imax; i++ ) {
					s += cabs1( ABv, oAB + ( ( i - k ) * sa1 ) + ( k * sa2 ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) );
				}
				RWORK[ offsetRWork + ( k * strideRWork ) ] += s;
			}
		} else {
			// Compute abs(A**H)*abs(X) + abs(B) for lower unit
			for ( k = 0; k < N; k++ ) {
				s = cabs1( Xv, oX + ( k * sx1 ) + ( j * sx2 ) );
				imax = Math.min( N - 1, k + kd );
				for ( i = k + 1; i <= imax; i++ ) {
					s += cabs1( ABv, oAB + ( ( i - k ) * sa1 ) + ( k * sa2 ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) );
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

		// Bound error from formula using zlacn2 to estimate the infinity-norm of inv(op(A)) * diag(W)
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] );
			} else {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		// Reverse communication loop for zlacn2
		while ( true ) {
			EST[ 0 ] = FERR[ offsetFERR + ( j * strideFERR ) ];
			zlacn2( N, WORK, strideWork, offsetWork + ( N * strideWork ), WORK, strideWork, offsetWork, EST, KASE, ISAVE, 1, 0 );
			FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(op(A)**H)
				ztbsv( uplo, transt, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork );
				for ( i = 0; i < N; i++ ) {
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
					mp = oW + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = WORKv[ mp ];
					wim = WORKv[ mp + 1 ];
					WORKv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					WORKv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				ztbsv( uplo, transn, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork );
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

export default ztbrfs;
