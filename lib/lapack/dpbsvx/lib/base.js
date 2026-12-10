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

import { maxnum, minnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlansb from '../../dlansb/lib/base.js';
import dlaqsb from '../../dlaqsb/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dpbcon from '../../dpbcon/lib/base.js';
import dpbequ from '../../dpbequ/lib/base.js';
import dpbrfs from '../../dpbrfs/lib/base.js';
import dpbtrf from '../../dpbtrf/lib/base.js';
import dpbtrs from '../../dpbtrs/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SMLNUM = dlamch( 'safe-minimum' );
const BIGNUM = 1.0 / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCOND_OUT = new Float64Array( 1 );
const AMAX = new Float64Array( 1 );


// MAIN //

/**
* Solves a real symmetric positive definite banded system A·X = B, optionally equilibrating, factoring, estimating the condition number, and computing error bounds.
*
* ## Notes
*
* -   On exit, `equed` is written to `equed[0]` as a string ('none' or 'yes').
* -   `rcond` is a single-element Float64Array for the reciprocal condition number.
* -   When `fact` is `'equilibrate'`, the routine may modify AB, S, and B.
*
* @private
* @param {('not-factored'|'equilibrate'|'factored')} fact - `'not-factored'`, `'factored'`, or `'equilibrate'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kd - number of superdiagonals (upper) or subdiagonals (lower) of band matrix
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Float64Array} AB - symmetric positive definite band matrix in band storage, (KD+1)-by-N
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} AFB - factored form in band storage (output if fact!='factored')
* @param {integer} strideAFB1 - stride of the first dimension of `AFB`
* @param {integer} strideAFB2 - stride of the second dimension of `AFB`
* @param {NonNegativeInteger} offsetAFB - starting index for `AFB`
* @param {Array<string>} equed - single-element array: on input if fact='factored', on output otherwise ('none' or 'yes')
* @param {Float64Array} S - scaling factors (length N; output if fact='equilibrate', input if fact='factored' and equed='yes')
* @param {integer} strideS - stride for S
* @param {NonNegativeInteger} offsetS - starting index for S
* @param {Float64Array} B - right-hand side matrix (column-major, N-by-NRHS)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} X - solution matrix (column-major, N-by-NRHS, output)
* @param {integer} strideX1 - stride of the first dimension of X
* @param {integer} strideX2 - stride of the second dimension of X
* @param {NonNegativeInteger} offsetX - starting index for X
* @param {Float64Array} rcond - single-element array for reciprocal condition number (output)
* @param {Float64Array} FERR - forward error bounds array (length NRHS, output)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - starting index for FERR
* @param {Float64Array} BERR - backward error bounds array (length NRHS, output)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - starting index for BERR
* @param {Float64Array} WORK - workspace array (length at least 3*N)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace array (length at least N)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info - 0 if successful, k>0 if leading minor of order k is not positive definite, N+1 if rcond < machine epsilon; `-11` if `S` has an entry that is not positive (`fact = 'factored'` with `equed` set)
*/
function dpbsvx( fact, uplo, N, kd, nrhs, AB, strideAB1, strideAB2, offsetAB, AFB, strideAFB1, strideAFB2, offsetAFB, equed, S, strideS, offsetS, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, rcond, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	const scondOut = SCOND_OUT;
	const amax = AMAX;
	let rcequ, scond, smin, smax, info, ncol, val, res, si, bi, xi, j1, i, j;

	info = 0;
	const nofact = ( fact === 'not-factored' );
	const equil = ( fact === 'equilibrate' );
	const upper = ( uplo === 'upper' );

	if ( nofact || equil ) {
		equed[ 0 ] = 'none';
		rcequ = false;
	} else {
		rcequ = ( equed[ 0 ] === 'yes' );
	}

	// If FACT='F' and EQUED='Y', compute SCOND from S (no quick return for N = 0 in the reference: the callees set RCOND = 1 and FERR = BERR = 0)
	scond = 1.0;
	if ( rcequ && N > 0 ) {
		smin = BIGNUM;
		smax = 0.0;
		for ( j = 0; j < N; j++ ) {
			val = S[ offsetS + ( j * strideS ) ];
			smin = minnum( smin, val );
			smax = maxnum( smax, val );
		}
		if ( smin <= 0.0 ) {
			return -11; // a scale factor that is not positive is an invalid argument
		}
		scond = maxnum( smin, SMLNUM ) / minnum( smax, BIGNUM );
	}

	// Equilibrate if requested
	if ( equil ) {
		// Compute row/column scaling factors
		res = dpbequ( uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, S, strideS, offsetS, scondOut, amax );
		if ( res === 0 ) {
			// Equilibrate the matrix
			dlaqsb( uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, S, strideS, offsetS, scondOut[ 0 ], amax[ 0 ], equed );
			rcequ = ( equed[ 0 ] === 'yes' );
			if ( rcequ ) {
				scond = scondOut[ 0 ];
			}
		}
	}

	// Scale the right-hand side if equilibration was applied
	if ( rcequ ) {
		for ( j = 0; j < nrhs; j++ ) {
			for ( i = 0; i < N; i++ ) {
				si = offsetS + ( i * strideS );
				bi = offsetB + ( i * strideB1 ) + ( j * strideB2 );
				B[ bi ] *= S[ si ];
			}
		}
	}

	if ( nofact || equil ) {
		// Copy AB to AFB and compute the Cholesky factorization
		if ( upper ) {
			// For upper band storage, copy column by column
			// For column j (0-based), rows from max(0, kd-j) to kd
			for ( j = 0; j < N; j++ ) {
				j1 = ( j - kd > 0 ) ? j - kd : 0;

				// Number of elements in this column: j - j1 + 1

				// They are stored in rows kd-(j-j1) through kd (0-based)
				ncol = j - j1 + 1;
				dcopy( ncol, AB, strideAB1, offsetAB + ( ( kd - j + j1 ) * strideAB1 ) + ( j * strideAB2 ), AFB, strideAFB1, offsetAFB + ( ( kd - j + j1 ) * strideAFB1 ) + ( j * strideAFB2 ));
			}
		} else {
			// For lower band storage, copy column by column
			// For column j (0-based), rows from 0 to min(kd, N-1-j)
			for ( j = 0; j < N; j++ ) {
				ncol = ( ( j + kd < N ) ? ( j + kd ) : ( N - 1 ) ) - j + 1;
				dcopy( ncol, AB, strideAB1, offsetAB + ( j * strideAB2 ), AFB, strideAFB1, offsetAFB + ( j * strideAFB2 ));
			}
		}

		info = dpbtrf( uplo, N, kd, AFB, strideAFB1, strideAFB2, offsetAFB );

		// Return if factorization failed (not positive definite)
		if ( info > 0 ) {
			rcond[ 0 ] = 0.0;
			return info;
		}
	}

	// Compute the norm of the matrix A (one-norm for symmetric = infinity-norm)
	const anorm = dlansb( 'one-norm', uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork );

	// Compute the reciprocal of the condition number of A
	dpbcon( uplo, N, kd, AFB, strideAFB1, strideAFB2, offsetAFB, anorm, rcond, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork );

	// Copy B to X
	dlacpy( 'all', N, nrhs, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX );

	// Solve the system A*X = B using the Cholesky factorization
	dpbtrs( uplo, N, kd, nrhs, AFB, strideAFB1, strideAFB2, offsetAFB, X, strideX1, strideX2, offsetX );

	// Improve the solution and compute error bounds
	dpbrfs( uplo, N, kd, nrhs, AB, strideAB1, strideAB2, offsetAB, AFB, strideAFB1, strideAFB2, offsetAFB, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork );

	// If equilibration was done, scale the solution and error bounds
	if ( rcequ ) {
		for ( j = 0; j < nrhs; j++ ) {
			for ( i = 0; i < N; i++ ) {
				si = offsetS + ( i * strideS );
				xi = offsetX + ( i * strideX1 ) + ( j * strideX2 );
				X[ xi ] *= S[ si ];
			}
		}
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] /= scond;
		}
	}

	// Set INFO = N + 1 if the matrix is singular to working precision
	if ( rcond[ 0 ] < EPS ) {
		info = N + 1;
	}

	return info;
}


// EXPORTS //

export default dpbsvx;
