/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { maxnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
import dgetrs from '../../dgetrs/lib/base.js';
import dlacn2 from '../../dlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_DGERFS = new Int32Array( 1 );
const EST_DGERFS = new Float64Array( 1 );
const ISAVE_DGERFS = new Int32Array( 3 );


// MAIN //

/**
* Improves the computed solution to a system of linear equations and provides
* error bounds and backward error estimates for the solution.
*
* Uses the LU factorization computed by dgetrf. The caller must supply
* WORK (Float64Array, size >= 3*N) and IWORK (Int32Array, size >= N).
*
* IPIV must contain 0-based pivot indices (as produced by dgetrf).
*
* @private
* @param {TransposeOperation} trans - specifies the form of the system: 'no-transpose' or 'transpose'
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Float64Array} A - original N-by-N matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} AF - LU-factored N-by-N matrix (from dgetrf)
* @param {integer} strideAF1 - stride of the first dimension of AF
* @param {integer} strideAF2 - stride of the second dimension of AF
* @param {NonNegativeInteger} offsetAF - index offset for AF
* @param {Int32Array} IPIV - pivot indices from dgetrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - index offset for IPIV
* @param {Float64Array} B - right-hand side matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {Float64Array} X - solution matrix (improved on exit)
* @param {integer} strideX1 - stride of the first dimension of X
* @param {integer} strideX2 - stride of the second dimension of X
* @param {NonNegativeInteger} offsetX - index offset for X
* @param {Float64Array} FERR - output forward error bounds (length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - index offset for FERR
* @param {Float64Array} BERR - output backward error bounds (length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - index offset for BERR
* @param {Float64Array} work - caller-provided workspace (size >= 3*N)
* @param {integer} strideWork - stride for work
* @param {NonNegativeInteger} offsetWork - index offset for work
* @param {Int32Array} iwork - caller-provided integer workspace (size >= N)
* @param {integer} strideIwork - stride for iwork
* @param {NonNegativeInteger} offsetIwork - index offset for iwork
* @returns {integer} info - 0 if successful
*/
function dgerfs( trans, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, work, strideWork, offsetWork, iwork, strideIwork, offsetIwork ) {
	let lstres, count, xk, s, i, j, k;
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
		transt = 'transpose';
	} else {
		transt = 'no-transpose';
	}

	// NZ = maximum number of nonzero elements in each row of A, plus 1
	const nz = N + 1;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Use caller-provided workspace arrays
	const WORK = work;
	const IWORK = iwork;
	const sw = strideWork;
	const wr = offsetWork + ( N * sw ); // WORK(N+1:2N): the residual
	const wx = offsetWork + ( 2 * N * sw ); // WORK(2N+1:3N): dlacn2's V
	const KASE = KASE_DGERFS;
	const EST = EST_DGERFS;
	const ISAVE = ISAVE_DGERFS;
	ISAVE.fill( 0 );

	// Do for each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		// Loop until stopping criterion is satisfied (label 20)
		while ( true ) {
			// Compute residual R = B - op(A) * X
			// Copy B(:,j) into WORK(N+1:2N)
			dcopy( N, B, strideB1, offsetB + ( j * strideB2 ), WORK, sw, wr );

			// WORK(N+1:2N) = B(:,j) - op(A) * X(:,j)
			dgemv( trans, N, N, -1.0, A, strideA1, strideA2, offsetA, X, strideX1, offsetX + ( j * strideX2 ), 1.0, WORK, sw, wr );

			// Compute componentwise relative backward error

			// WORK(1:N) = abs(B(:,j))
			for ( i = 0; i < N; i++ ) {
				WORK[ offsetWork + ( i * sw ) ] = Math.abs( B[ offsetB + ( i * strideB1 ) + ( j * strideB2 ) ] );
			}

			// Compute abs(op(A))*abs(X) + abs(B)
			if ( notran ) {
				for ( k = 0; k < N; k++ ) {
					xk = Math.abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
					for ( i = 0; i < N; i++ ) {
						WORK[ offsetWork + ( i * sw ) ] += Math.abs( A[ offsetA + ( i * strideA1 ) + ( k * strideA2 ) ] ) * xk;
					}
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = 0.0;
					for ( i = 0; i < N; i++ ) {
						s += Math.abs( A[ offsetA + ( i * strideA1 ) + ( k * strideA2 ) ] ) * Math.abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] );
					}
					WORK[ offsetWork + ( k * sw ) ] += s;
				}
			}

			// Compute BERR(j)
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( WORK[ offsetWork + ( i * sw ) ] > safe2 ) {
					s = maxnum( s, Math.abs( WORK[ wr + ( i * sw ) ] ) / WORK[ offsetWork + ( i * sw ) ] );
				} else {
					s = maxnum( s, ( Math.abs( WORK[ wr + ( i * sw ) ] ) + safe1 ) / ( WORK[ offsetWork + ( i * sw ) ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + ( j * strideBERR ) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				// Update solution and try again
				// Solve op(A) * dx = R using the LU factorization
				dgetrs( trans, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, wr );

				// X(:,j) += dx
				daxpy( N, 1.0, WORK, sw, wr, X, strideX1, offsetX + ( j * strideX2 ) );

				lstres = s;
				count += 1;
			} else {
				break;
			}
		}

		// Bound error from formula using DLACN2 to estimate the infinity-norm
		// Of inv(op(A)) * diag(W)

		// Set up WORK(1:N) = abs(R) + NZ*EPS*(abs(op(A))*abs(X)+abs(B))
		for ( i = 0; i < N; i++ ) {
			if ( WORK[ offsetWork + ( i * sw ) ] > safe2 ) {
				WORK[ offsetWork + ( i * sw ) ] = Math.abs( WORK[ wr + ( i * sw ) ] ) + ( nz * EPS * WORK[ offsetWork + ( i * sw ) ] );
			} else {
				WORK[ offsetWork + ( i * sw ) ] = Math.abs( WORK[ wr + ( i * sw ) ] ) + ( nz * EPS * WORK[ offsetWork + ( i * sw ) ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		// dlacn2 reverse communication loop (label 100)
		while ( true ) {
			EST[ 0 ] = FERR[ offsetFERR + ( j * strideFERR ) ];
			dlacn2( N, WORK, sw, wx, WORK, sw, wr, IWORK, strideIwork, offsetIwork, EST, KASE, ISAVE, 1, 0 );
			FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W)*inv(op(A)**T)
				dgetrs( transt, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, wr );
				for ( i = 0; i < N; i++ ) {
					WORK[ wr + ( i * sw ) ] = WORK[ offsetWork + ( i * sw ) ] * WORK[ wr + ( i * sw ) ];
				}
			} else {
				// Multiply by inv(op(A))*diag(W)
				for ( i = 0; i < N; i++ ) {
					WORK[ wr + ( i * sw ) ] = WORK[ offsetWork + ( i * sw ) ] * WORK[ wr + ( i * sw ) ];
				}
				dgetrs( trans, N, 1, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, wr );
			}
		}

		// Normalize error
		lstres = 0.0;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, Math.abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] ) );
		}
		if ( lstres !== 0.0 ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = FERR[ offsetFERR + ( j * strideFERR ) ] / lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default dgerfs;
