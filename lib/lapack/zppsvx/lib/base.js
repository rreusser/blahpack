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

import mixed from '../../../mixed.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlanhp from '../../zlanhp/lib/base.js';
import zlaqhp from '../../zlaqhp/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import zppcon from '../../zppcon/lib/base.js';
import zppequ from '../../zppequ/lib/base.js';
import zpprfs from '../../zpprfs/lib/base.js';
import zpptrf from '../../zpptrf/lib/base.js';
import zpptrs from '../../zpptrs/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SMLNUM = dlamch( 'safe-minimum' );
const BIGNUM = 1.0 / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCOND_OUT = new Float64Array( 1 );
const AMAX = new Float64Array( 1 );


// MAIN //

/**
* Solves a complex Hermitian positive definite system A·X = B where A is stored in packed format, optionally equilibrating, factoring, estimating the condition number, and computing error bounds.
*
* ## Notes
*
* -   On exit, `equed` is written to `equed[0]` as a string ('none' or 'yes').
* -   `rcond` is a single-element Float64Array for the reciprocal condition number.
* -   When `fact` is `'equilibrate'`, the routine may modify AP, S, and B.
*
* @private
* @param {('not-factored'|'equilibrate'|'factored')} fact - `'not-factored'`, `'factored'`, or `'equilibrate'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} AP - Hermitian positive definite matrix in packed storage (length N*(N+1)/2)
* @param {integer} strideAP - stride for AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (in complex elements)
* @param {Complex128Array} AFP - factored form in packed storage (output if fact!='factored')
* @param {integer} strideAFP - stride for AFP (in complex elements)
* @param {NonNegativeInteger} offsetAFP - starting index for AFP (in complex elements)
* @param {Array<string>} equed - single-element array: on input if fact='factored', on output otherwise ('none' or 'yes')
* @param {Float64Array} S - scaling factors (length N; output if fact='equilibrate', input if fact='factored' and equed='yes')
* @param {integer} strideS - stride for S
* @param {NonNegativeInteger} offsetS - starting index for S
* @param {Complex128Array} B - right-hand side matrix (column-major, N-by-NRHS, in complex elements)
* @param {integer} strideB1 - stride of the first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (in complex elements)
* @param {Complex128Array} X - solution matrix (column-major, N-by-NRHS, output, in complex elements)
* @param {integer} strideX1 - stride of the first dimension of X (in complex elements)
* @param {integer} strideX2 - stride of the second dimension of X (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for X (in complex elements)
* @param {Float64Array} rcond - single-element array for reciprocal condition number (output)
* @param {Float64Array} FERR - forward error bounds array (length NRHS, output)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - starting index for FERR
* @param {Float64Array} BERR - backward error bounds array (length NRHS, output)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - starting index for BERR
* @param {Complex128Array} WORK - complex workspace array (length at least 2*N)
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @param {Float64Array} RWORK - real workspace array (length at least N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 if successful, k>0 if leading minor of order k is not positive definite (from zpptrf), N+1 if rcond < machine epsilon; `-8` if `S` has an entry that is not positive (`fact = 'factored'` with `equed` set)
*/
function zppsvx( fact, uplo, N, nrhs, AP, strideAP, offsetAP, AFP, strideAFP, offsetAFP, equed, S, strideS, offsetS, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, rcond, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) { // eslint-disable-line max-len, max-params
	const scondOut = SCOND_OUT;
	const amax = AMAX;
	let rcequ, scond = NaN, smin, smax, info, nAP, val, res, bi, xi, si, zr, zi, i, j;

	info = 0;
	const nofact = ( fact === 'not-factored' );
	const equil = ( fact === 'equilibrate' );

	if ( nofact || equil ) {
		equed[ 0 ] = 'none';
		rcequ = false;
	} else {
		rcequ = ( equed[ 0 ] === 'yes' );
	}

	// Reinterpret complex arrays as Float64 views for element-wise real scaling
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );
	const sB = strideB1 * 2;
	const oB = offsetB * 2;
	const sX = strideX1 * 2;
	const oX = offsetX * 2;

	// If FACT='F' and EQUED='Y', compute SCOND from S
	if ( rcequ ) {
		smin = BIGNUM;
		smax = 0.0;
		for ( j = 0; j < N; j++ ) {
			val = S[ offsetS + ( j * strideS ) ];
			smin = minnum( smin, val );
			smax = maxnum( smax, val );
		}
		if ( smin <= 0.0 ) {
			return -8; // a scale factor that is not positive is an invalid argument
		}
		scond = maxnum( smin, SMLNUM ) / minnum( smax, BIGNUM );
	}

	// Equilibrate if requested
	if ( equil ) {
		// Compute row/column scaling factors
		res = zppequ( uplo, N, AP, strideAP, offsetAP, S, strideS, offsetS, scondOut, amax );
		if ( res === 0 ) {
			// Equilibrate the matrix
			zlaqhp( uplo, N, AP, strideAP, offsetAP, S, strideS, offsetS, scondOut[ 0 ], amax[ 0 ], equed );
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
				si = S[ offsetS + ( i * strideS ) ];
				bi = oB + ( i * sB ) + ( j * strideB2 * 2 );
				zr = Bv[ bi ];
				zi = Bv[ bi + 1 ];
				Bv[ bi ] = mixed.rmulRe( si, zr, zi );
				Bv[ bi + 1 ] = mixed.rmulIm( si, zr, zi );
			}
		}
	}

	if ( nofact || equil ) {
		// Copy AP to AFP and compute the Cholesky factorization
		nAP = ( N * ( N + 1 ) / 2 ) | 0;
		zcopy( nAP, AP, strideAP, offsetAP, AFP, strideAFP, offsetAFP );
		info = zpptrf( uplo, N, AFP, strideAFP, offsetAFP );

		// Return if factorization failed (not positive definite)
		if ( info > 0 ) {
			rcond[ 0 ] = 0.0;
			return info;
		}
	}

	// Compute the norm of the matrix A (infinity-norm)
	const anorm = zlanhp( 'inf-norm', uplo, N, AP, strideAP, offsetAP, RWORK, strideRWork, offsetRWork );

	// Compute the reciprocal of the condition number of A
	zppcon( uplo, N, AFP, strideAFP, offsetAFP, anorm, rcond, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork );

	// Copy B to X
	zlacpy( 'all', N, nrhs, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX );

	// Solve the system A*X = B using the Cholesky factorization
	zpptrs( uplo, N, nrhs, AFP, strideAFP, offsetAFP, X, strideX1, strideX2, offsetX );

	// Improve the solution and compute error bounds
	zpprfs( uplo, N, nrhs, AP, strideAP, offsetAP, AFP, strideAFP, offsetAFP, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork );

	// If equilibration was done, scale the solution and error bounds
	if ( rcequ ) {
		for ( j = 0; j < nrhs; j++ ) {
			for ( i = 0; i < N; i++ ) {
				si = S[ offsetS + ( i * strideS ) ];
				xi = oX + ( i * sX ) + ( j * strideX2 * 2 );
				zr = Xv[ xi ];
				zi = Xv[ xi + 1 ];
				Xv[ xi ] = mixed.rmulRe( si, zr, zi );
				Xv[ xi + 1 ] = mixed.rmulIm( si, zr, zi );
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

export default zppsvx;
