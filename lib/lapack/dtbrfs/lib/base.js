/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

const abs = Math.abs;
import { maxnum } from '../../../util.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dtbmv from '../../../blas/dtbmv/lib/base.js';
import dtbsv from '../../../blas/dtbsv/lib/base.js';
import dlacn2 from './../../dlacn2/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_DTBRFS = new Int32Array( 1 );
const ISAVE_DTBRFS = new Int32Array( 3 );
const EST_DTBRFS = new Float64Array( 1 );


// MAIN //

/**
* Provides error bounds and backward error estimates for the solution to a system of linear equations with a triangular band coefficient matrix.
*
* Given a triangular band matrix A (with KD super- or sub-diagonals) and its computed solution X to A·X = B (or Aᵀ·X = B), this routine computes:
*
* -   FERR: componentwise relative forward error bound for each solution vector
* -   BERR: componentwise relative backward error for each solution vector
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kd - number of super- or sub-diagonals of A
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Float64Array} AB - triangular band matrix A in band storage, shape [KD+1, N]
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} B - right-hand side matrix B, shape [N, nrhs]
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Float64Array} X - solution matrix X, shape [N, nrhs]
* @param {integer} strideX1 - stride of the first dimension of `X`
* @param {integer} strideX2 - stride of the second dimension of `X`
* @param {NonNegativeInteger} offsetX - starting index for `X`
* @param {Float64Array} FERR - output array of length nrhs for forward error bounds
* @param {integer} strideFERR - stride length for `FERR`
* @param {NonNegativeInteger} offsetFERR - starting index for `FERR`
* @param {Float64Array} BERR - output array of length nrhs for backward errors
* @param {integer} strideBERR - stride length for `BERR`
* @param {NonNegativeInteger} offsetBERR - starting index for `BERR`
* @param {Float64Array} WORK - workspace array of length 3*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace array of length N
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code (0 = success)
*/
function dtbrfs( uplo, trans, diag, N, kd, nrhs, AB, strideAB1, strideAB2, offsetAB, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let lstres, xk, s, i, j, k;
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

	// Set transpose type for condition estimation
	if ( notran ) {
		transtLong = 'transpose';
	} else {
		transtLong = 'no-transpose';
	}

	// NZ = maximum number of nonzero entries in each row of A, plus 1
	const nz = kd + 2;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Workspace: WORK(1..N) = bounds, WORK(N+1..2N) = residual, WORK(2N+1..3N) = dlacn2 V
	const ow = offsetWork;
	const ow2 = offsetWork + ( N * strideWork );

	// Allocate state arrays for dlacn2
	const KASE = KASE_DTBRFS;
	const ISAVE = ISAVE_DTBRFS;
	const EST = EST_DTBRFS;

	// Loop over each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		// Compute residual: WORK(N+1..2N) = op(A)*X(:,j) - B(:,j)

		// Copy X(:,j) into WORK(N+1..2N)
		dcopy( N, X, strideX1, offsetX + ( j * strideX2 ), WORK, strideWork, ow2 );

		// Multiply: WORK(N+1..2N) = op(A) * WORK(N+1..2N)
		dtbmv( uplo, trans, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, ow2 );

		// Subtract B(:,j): WORK(N+1..2N) -= B(:,j)
		daxpy( N, -ONE, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, ow2 );

		// Compute componentwise bound in WORK(1..N): WORK(i) = |B(i,j)| initially
		for ( i = 0; i < N; i++ ) {
			WORK[ ow + ( i * strideWork ) ] = abs( B[ offsetB + ( i * strideB1 ) + ( j * strideB2 ) ] );
		}

		if ( notran ) {
			// Compute |A|*|X(:,j)|
			if ( upper ) {
				if ( nounit ) {
					for ( k = 0; k < N; k++ ) {
						xk = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
						for ( i = Math.max( 0, k - kd ); i <= k; i++ ) {
							// AB index: row = kd + i - k (Fortran: kd+1+i-k), col = k
							WORK[ ow + ( i * strideWork ) ] += abs( AB[ offsetAB + ( ( kd + i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * xk;
						}
					}
				} else {
					for ( k = 0; k < N; k++ ) {
						xk = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
						for ( i = Math.max( 0, k - kd ); i < k; i++ ) {
							WORK[ ow + ( i * strideWork ) ] += abs( AB[ offsetAB + ( ( kd + i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * xk;
						}
						WORK[ ow + ( k * strideWork ) ] += xk;
					}
				}
			} else if ( nounit ) {
				// Lower, non-unit
				for ( k = 0; k < N; k++ ) {
					xk = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
					for ( i = k; i <= Math.min( N - 1, k + kd ); i++ ) {
						// AB index: row = i - k (Fortran: 1+i-k), col = k
						WORK[ ow + ( i * strideWork ) ] += abs( AB[ offsetAB + ( ( i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * xk;
					}
				}
			} else {
				// Lower, unit
				for ( k = 0; k < N; k++ ) {
					xk = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
					for ( i = k + 1; i <= Math.min( N - 1, k + kd ); i++ ) {
						WORK[ ow + ( i * strideWork ) ] += abs( AB[ offsetAB + ( ( i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * xk;
					}
					WORK[ ow + ( k * strideWork ) ] += xk;
				}
			}
		} else if ( upper ) {
			// Transpose: compute |A^T|*|X(:,j)| = (|A|^T)*|X(:,j)|, upper
			if ( nounit ) {
				for ( k = 0; k < N; k++ ) {
					s = ZERO;
					for ( i = Math.max( 0, k - kd ); i <= k; i++ ) {
						s += abs( AB[ offsetAB + ( ( kd + i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] );
					}
					WORK[ ow + ( k * strideWork ) ] += s;
				}
			} else {
				for ( k = 0; k < N; k++ ) {
					s = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
					for ( i = Math.max( 0, k - kd ); i < k; i++ ) {
						s += abs( AB[ offsetAB + ( ( kd + i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] );
					}
					WORK[ ow + ( k * strideWork ) ] += s;
				}
			}
		} else if ( nounit ) {
			// Transpose, lower, non-unit
			for ( k = 0; k < N; k++ ) {
				s = ZERO;
				for ( i = k; i <= Math.min( N - 1, k + kd ); i++ ) {
					s += abs( AB[ offsetAB + ( ( i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] );
				}
				WORK[ ow + ( k * strideWork ) ] += s;
			}
		} else {
			// Transpose, lower, unit
			for ( k = 0; k < N; k++ ) {
				s = abs( X[ offsetX + ( k * strideX1 ) + ( j * strideX2 ) ] );
				for ( i = k + 1; i <= Math.min( N - 1, k + kd ); i++ ) {
					s += abs( AB[ offsetAB + ( ( i - k ) * strideAB1 ) + ( k * strideAB2 ) ] ) * abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] );
				}
				WORK[ ow + ( k * strideWork ) ] += s;
			}
		}

		// Compute componentwise relative backward error: BERR(j)
		s = ZERO;
		for ( i = 0; i < N; i++ ) {
			if ( WORK[ ow + ( i * strideWork ) ] > safe2 ) {
				s = maxnum( s, abs( WORK[ ow2 + ( i * strideWork ) ] ) / WORK[ ow + ( i * strideWork ) ] );
			} else {
				s = maxnum( s, ( abs( WORK[ ow2 + ( i * strideWork ) ] ) + safe1 ) / ( WORK[ ow + ( i * strideWork ) ] + safe1 ) );
			}
		}
		BERR[ offsetBERR + ( j * strideBERR ) ] = s;

		// Estimate forward error bound using dlacn2

		// Set up the right-hand side for the condition estimator
		for ( i = 0; i < N; i++ ) {
			if ( WORK[ ow + ( i * strideWork ) ] > safe2 ) {
				WORK[ ow + ( i * strideWork ) ] = abs( WORK[ ow2 + ( i * strideWork ) ] ) + ( nz * EPS * WORK[ ow + ( i * strideWork ) ] );
			} else {
				WORK[ ow + ( i * strideWork ) ] = abs( WORK[ ow2 + ( i * strideWork ) ] ) + ( nz * EPS * WORK[ ow + ( i * strideWork ) ] ) + safe1;
			}
		}

		// Reverse communication loop for condition estimation
		KASE[ 0 ] = 0;
		EST[ 0 ] = 0.0;
		ISAVE[ 0 ] = 0;
		ISAVE[ 1 ] = 0;
		ISAVE[ 2 ] = 0;
		while ( true ) { // eslint-disable-line no-constant-condition
			dlacn2( N, WORK, strideWork, offsetWork + ( 2 * N * strideWork ), WORK, strideWork, ow2, IWORK, strideIWork, offsetIWork, EST, KASE, ISAVE, 1, 0 );
			if ( KASE[ 0 ] === 0 ) {
				break;
			}
			if ( KASE[ 0 ] === 1 ) {
				// Multiply by inv(op(A))^T: solve op(A)^T * x = work(N+1..2N)
				dtbsv( uplo, transtLong, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, ow2 );

				// Scale by WORK(1..N)
				for ( i = 0; i < N; i++ ) {
					WORK[ ow2 + ( i * strideWork ) ] = WORK[ ow + ( i * strideWork ) ] * WORK[ ow2 + ( i * strideWork ) ];
				}
			} else {
				// KASE === 2: scale then solve
				for ( i = 0; i < N; i++ ) {
					WORK[ ow2 + ( i * strideWork ) ] = WORK[ ow + ( i * strideWork ) ] * WORK[ ow2 + ( i * strideWork ) ];
				}
				// Solve op(A) * x = work(N+1..2N)
				dtbsv( uplo, trans, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, ow2 );
			}
		}

		// Copy EST result to FERR(j) and normalize by max element of X(:,j)
		FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];
		lstres = ZERO;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, abs( X[ offsetX + ( i * strideX1 ) + ( j * strideX2 ) ] ) );
		}
		if ( lstres !== ZERO ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] /= lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default dtbrfs;
