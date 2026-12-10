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

import { maxnum, minnum } from '../../../util.js';
import dgeequ from '../../dgeequ/lib/base.js';
import dlaqge from '../../dlaqge/lib/base.js';
import dgetrf from '../../dgetrf/lib/base.js';
import dgetrs from '../../dgetrs/lib/base.js';
import dgerfs from '../../dgerfs/lib/base.js';
import dgecon from '../../dgecon/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlantr from '../../dlantr/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SMLNUM = dlamch( 'safe-minimum' );
const BIGNUM = 1.0 / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ROWCND_OUT = new Float64Array( 1 );
const COLCND_OUT = new Float64Array( 1 );
const AMAX = new Float64Array( 1 );
const RCOND_DGESVX = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the ratio of the smallest to the largest of N positive scale factors (`1` if `N = 0`).
*
* @private
* @param {NonNegativeInteger} N - number of scale factors
* @param {Float64Array} s - scale factors
* @param {integer} stride - stride length for `s`
* @param {NonNegativeInteger} offset - starting index for `s`
* @returns {number} ratio
*/
function scaleCond( N, s, stride, offset ) {
	let rcmin;
	let rcmax;
	let j;
	if ( N === 0 ) {
		return 1.0;
	}
	rcmin = BIGNUM;
	rcmax = 0.0;
	for ( j = 0; j < N; j++ ) {
		rcmin = minnum( rcmin, s[ offset + ( j * stride ) ] );
		rcmax = maxnum( rcmax, s[ offset + ( j * stride ) ] );
	}
	return maxnum( rcmin, SMLNUM ) / minnum( rcmax, BIGNUM );
}

/**
* Returns the smallest of `BIGNUM` and N scale factors, ignoring NaN as the reference's MIN does.
*
* @private
* @param {NonNegativeInteger} N - number of scale factors
* @param {Float64Array} s - scale factors
* @param {integer} stride - stride length for `s`
* @param {NonNegativeInteger} offset - starting index for `s`
* @returns {number} smallest scale factor
*/
function minScale( N, s, stride, offset ) {
	let rcmin;
	let j;
	rcmin = BIGNUM;
	for ( j = 0; j < N; j++ ) {
		rcmin = minnum( rcmin, s[ offset + ( j * stride ) ] );
	}
	return rcmin;
}


// MAIN //

/**
* Expert driver for solving a real system of linear equations A·X = B
* using the LU factorization. Provides equilibration, condition estimation,
* iterative refinement, and error bounds.
*
* FACT controls whether to factor, equilibrate+factor, or use pre-factored:
*   'N' - factor A, no equilibration
*   'E' - equilibrate if needed, then factor
*   'F' - use pre-factored AF and IPIV (and pre-computed R,C if equilibrated)
*
* TRANS specifies the system:
*   'N' - A * X = B
*   'T' or 'C' - A^T * X = B
*
* EQUED (input if FACT='F', output otherwise):
*   'N' - no equilibration
*   'R' - row equilibration (A premultiplied by diag(R))
*   'C' - column equilibration (A postmultiplied by diag(C))
*   'B' - both row and column equilibration
*
* Returns { info, equed, rcond, rpvgrw } where:
*   info: 0=success, i (1-based)=U(i,i) is zero, N+1=singular to working precision
*   equed: equilibration type applied
*   rcond: reciprocal condition number estimate
*   rpvgrw: reciprocal pivot growth factor
*
* @private
* @param {('not-factored'|'equilibrate'|'factored')} fact - `'not-factored'`, `'equilibrate'`, or `'factored'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Float64Array} A - N-by-N matrix (may be equilibrated on exit)
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} AF - N-by-N factored matrix (output)
* @param {integer} strideAF1 - stride of the first dimension of AF
* @param {integer} strideAF2 - stride of the second dimension of AF
* @param {NonNegativeInteger} offsetAF - index offset for AF
* @param {Int32Array} IPIV - pivot indices (0-based, output)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - index offset for IPIV
* @param {Array<string>} equed - equilibration type (input if FACT=`'factored'`)
* @param {Float64Array} r - row scale factors
* @param {integer} strideR - stride for r
* @param {NonNegativeInteger} offsetR - index offset for r
* @param {Float64Array} c - column scale factors
* @param {integer} strideC - stride for c
* @param {NonNegativeInteger} offsetC - index offset for c
* @param {Float64Array} B - N-by-NRHS right-hand side (may be scaled on exit)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {Float64Array} X - N-by-NRHS solution matrix (output)
* @param {integer} strideX1 - stride of the first dimension of X
* @param {integer} strideX2 - stride of the second dimension of X
* @param {NonNegativeInteger} offsetX - index offset for X
* @param {Float64Array} rcond - output (length-1 array): the estimate of the reciprocal condition number of the matrix A after equilibration (if done)
* @param {Float64Array} FERR - forward error bounds (output, length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - index offset for FERR
* @param {Float64Array} BERR - backward error bounds (output, length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - index offset for BERR
* @param {Float64Array} WORK - workspace array (length >= max(1, 4*N))
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - index offset for WORK
* @param {Int32Array} IWORK - integer workspace array (length >= N)
* @param {integer} strideIwork - stride for IWORK
* @param {NonNegativeInteger} offsetIwork - index offset for IWORK
* @returns {integer} status code (INFO); `-11` if `r`, or `-12` if `c` has an entry that is not positive (`fact = 'factored'` with `equed` set)
*/
function dgesvx( fact, trans, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, equed, r, strideR, offsetR, c, strideC, offsetC, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, rcond, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, IWORK, strideIwork, offsetIwork ) { // eslint-disable-line max-params
	const rowcndOut = ROWCND_OUT;
	const colcndOut = COLCND_OUT;
	const amax = AMAX;
	let rpvgrw, rowequ, colequ, colcnd = NaN, rowcnd = NaN, info, db, dx, eq, i, j;
	/** @type {('one-norm'|'max'|'inf-norm'|'frobenius')} */
	let norm;

	const nofact = ( fact === 'not-factored' );
	const equil = ( fact === 'equilibrate' );
	const notran = ( trans === 'no-transpose' );

	if ( nofact || equil ) {
		equed[ 0 ] = 'none';
		rowequ = false;
		colequ = false;
	} else {
		rowequ = ( equed[ 0 ] === 'row' || equed[ 0 ] === 'both' );
		colequ = ( equed[ 0 ] === 'column' || equed[ 0 ] === 'both' );

		// FACT = 'F': ROWCND/COLCND come from the supplied R and C (dgesvx.f lines 432-459)
		// A scale factor that is not positive is an invalid argument (INFO = -11 for R, -12 for C)
		if ( rowequ ) {
			if ( minScale( N, r, strideR, offsetR ) <= 0.0 ) {
				return -11;
			}
			rowcnd = scaleCond( N, r, strideR, offsetR );
		}
		if ( colequ ) {
			if ( minScale( N, c, strideC, offsetC ) <= 0.0 ) {
				return -12;
			}
			colcnd = scaleCond( N, c, strideC, offsetC );
		}
	}

	// No quick return: the reference factors A and computes RCOND and RPVGRW for any N and NRHS

	// Equilibrate if requested
	if ( equil ) {
		eq = dgeequ( N, N, A, strideA1, strideA2, offsetA, r, strideR, offsetR, c, strideC, offsetC, rowcndOut, colcndOut, amax );
		rowcnd = rowcndOut[ 0 ];
		colcnd = colcndOut[ 0 ];

		if ( eq === 0 ) {
			// Equilibrate the matrix
			dlaqge( N, N, A, strideA1, strideA2, offsetA, r, strideR, offsetR, c, strideC, offsetC, rowcnd, colcnd, amax[ 0 ], equed );
			rowequ = ( equed[ 0 ] === 'row' || equed[ 0 ] === 'both' );
			colequ = ( equed[ 0 ] === 'column' || equed[ 0 ] === 'both' );
		}
	}

	// Scale the right-hand side
	if ( notran ) {
		if ( rowequ ) {
			for ( j = 0; j < nrhs; j++ ) {
				db = offsetB + ( j * strideB2 );
				for ( i = 0; i < N; i++ ) {
					B[ db + ( i * strideB1 ) ] = r[ offsetR + ( i * strideR ) ] * B[ db + ( i * strideB1 ) ];
				}
			}
		}
	} else if ( colequ ) {
		for ( j = 0; j < nrhs; j++ ) {
			db = offsetB + ( j * strideB2 );
			for ( i = 0; i < N; i++ ) {
				B[ db + ( i * strideB1 ) ] = c[ offsetC + ( i * strideC ) ] * B[ db + ( i * strideB1 ) ];
			}
		}
	}

	if ( nofact || equil ) {
		// Copy A to AF
		dlacpy( 'all', N, N, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF );

		// Compute the LU factorization
		info = dgetrf( N, N, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV );

		if ( info > 0 ) {
			// Compute reciprocal pivot growth factor of leading rank-deficient columns
			rpvgrw = dlantr( 'max', 'upper', 'non-unit', info, info, AF, strideAF1, strideAF2, offsetAF, WORK, strideWork, offsetWork );
			if ( rpvgrw === 0.0 ) {
				rpvgrw = 1.0;
			} else {
				rpvgrw = dlange( 'max', N, info, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) / rpvgrw;
			}
			rcond[ 0 ] = 0.0;
			WORK[ offsetWork ] = rpvgrw;
			return info;
		}
	}

	// Compute the norm of A and the reciprocal pivot growth factor
	if ( notran ) {
		norm = 'one-norm';
	} else {
		norm = 'inf-norm';
	}
	const anorm = dlange( norm, N, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
	rpvgrw = dlantr( 'max', 'upper', 'non-unit', N, N, AF, strideAF1, strideAF2, offsetAF, WORK, strideWork, offsetWork );
	if ( rpvgrw === 0.0 ) {
		rpvgrw = 1.0;
	} else {
		rpvgrw = dlange( 'max', N, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) / rpvgrw;
	}

	// Compute the reciprocal of the condition number
	const RCOND = RCOND_DGESVX;
	dgecon( norm, N, AF, strideAF1, strideAF2, offsetAF, anorm, RCOND, WORK, strideWork, offsetWork, IWORK, strideIwork, offsetIwork );
	rcond[ 0 ] = RCOND[ 0 ];

	// Compute the solution matrix X
	dlacpy( 'all', N, nrhs, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX );

	dgetrs( trans, N, nrhs, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, X, strideX1, strideX2, offsetX );

	// Use iterative refinement to improve the solution
	dgerfs( trans, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, IWORK, strideIwork, offsetIwork );

	// Transform the solution matrix X to a solution of the original system
	if ( notran ) {
		if ( colequ ) {
			for ( j = 0; j < nrhs; j++ ) {
				dx = offsetX + ( j * strideX2 );
				for ( i = 0; i < N; i++ ) {
					X[ dx + ( i * strideX1 ) ] = c[ offsetC + ( i * strideC ) ] * X[ dx + ( i * strideX1 ) ];
				}
			}
			for ( j = 0; j < nrhs; j++ ) {
				FERR[ offsetFERR + ( j * strideFERR ) ] = FERR[ offsetFERR + ( j * strideFERR ) ] / colcnd;
			}
		}
	} else if ( rowequ ) {
		for ( j = 0; j < nrhs; j++ ) {
			dx = offsetX + ( j * strideX2 );
			for ( i = 0; i < N; i++ ) {
				X[ dx + ( i * strideX1 ) ] = r[ offsetR + ( i * strideR ) ] * X[ dx + ( i * strideX1 ) ];
			}
		}
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = FERR[ offsetFERR + ( j * strideFERR ) ] / rowcnd;
		}
	}

	// Set INFO = N+1 if the matrix is singular to working precision
	info = 0;
	if ( rcond[ 0 ] < EPS ) {
		info = N + 1;
	}

	WORK[ offsetWork ] = rpvgrw;
	return info;
}


// EXPORTS //

export default dgesvx;
