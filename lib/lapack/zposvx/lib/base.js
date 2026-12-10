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

import mixed from '../../../mixed.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import zpoequ from '../../zpoequ/lib/base.js';
import zlaqhe from '../../zlaqhe/lib/base.js';
import zpotrf from '../../zpotrf/lib/base.js';
import zpotrs from '../../zpotrs/lib/base.js';
import zporfs from '../../zporfs/lib/base.js';
import zpocon from '../../zpocon/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlanhe from '../../zlanhe/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SMLNUM = dlamch( 'safe-minimum' );
const BIGNUM = 1.0 / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCOND_OUT = new Float64Array( 1 );
const AMAX = new Float64Array( 1 );


// MAIN //

/**
* Expert driver for solving a complex Hermitian positive definite system of
* linear equations A·X = B, using the Cholesky factorization A = Uᴴ·U or
* A = L·Lᴴ. Provides equilibration, condition estimation, iterative
* refinement, and error bounds.
*
* FACT controls whether to factor, equilibrate+factor, or use pre-factored:
*   'not-factored' - factor A, no equilibration
*   'equilibrate' - equilibrate if needed, then factor
*   'factored' - use pre-factored AF (and pre-computed S if equilibrated)
*
* UPLO specifies whether the upper or lower triangle of A is stored:
*   'upper' - upper triangle
*   'lower' - lower triangle
*
* EQUED (input if FACT='factored', output otherwise):
*   'none' - no equilibration
*   'yes' - equilibration was done (A replaced by diag(S)_A_diag(S))
*
* Returns { info, equed, rcond } where:
*   info: 0=success, i (1-based)=leading minor not positive definite, N+1=singular to working precision
*   equed: equilibration type applied
*   rcond: reciprocal condition number estimate
*
* @private
* @param {('not-factored'|'equilibrate'|'factored')} fact - 'not-factored', 'equilibrate', or 'factored'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} A - N-by-N Hermitian positive definite matrix (may be equilibrated on exit)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (complex elements)
* @param {Complex128Array} AF - N-by-N factored matrix (output)
* @param {integer} strideAF1 - stride of the first dimension of AF (complex elements)
* @param {integer} strideAF2 - stride of the second dimension of AF (complex elements)
* @param {NonNegativeInteger} offsetAF - index offset for AF (complex elements)
* @param {Array<string>} equed - equilibration type (input if FACT='factored')
* @param {Float64Array} s - scaling factors (input if FACT='factored' and equed='yes', output if FACT='equilibrate')
* @param {integer} strideS - stride for s
* @param {NonNegativeInteger} offsetS - index offset for s
* @param {Complex128Array} B - N-by-NRHS right-hand side (may be scaled on exit)
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (complex elements)
* @param {Complex128Array} X - N-by-NRHS solution matrix (output)
* @param {integer} strideX1 - stride of the first dimension of X (complex elements)
* @param {integer} strideX2 - stride of the second dimension of X (complex elements)
* @param {NonNegativeInteger} offsetX - index offset for X (complex elements)
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Float64Array} FERR - forward error bounds (output, length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - index offset for FERR
* @param {Float64Array} BERR - backward error bounds (output, length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - index offset for BERR
* @param {Complex128Array} WORK - workspace of length 2*N (complex)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - index offset for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace of length N
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - index offset for RWORK
* @returns {integer} status code (INFO); `-10` if `s` has an entry that is not positive (`fact = 'factored'` with `equed` set)
*/
function zposvx( fact, uplo, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, equed, s, strideS, offsetS, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, rcond, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	const scondOut = SCOND_OUT;
	const amax = AMAX;
	let rcequ, scond = NaN, smax, smin, info, Bv, Xv, sb1, sb2, sx1, sx2, oB, oX, db;
	let dx, eq, si, zr, zi, ia, i, j;

	const nofact = ( fact === 'not-factored' );
	const equil = ( fact === 'equilibrate' );

	if ( nofact || equil ) {
		equed[ 0 ] = 'none';
		rcequ = false;
	} else {
		rcequ = ( equed[ 0 ] === 'yes' );
		if ( rcequ ) {
			smin = BIGNUM;
			smax = 0.0;
			for ( j = 0; j < N; j++ ) {
				smin = minnum( smin, s[ offsetS + ( j * strideS ) ] );
				smax = maxnum( smax, s[ offsetS + ( j * strideS ) ] );
			}
			if ( smin <= 0.0 ) {
				return -10; // a scale factor that is not positive is an invalid argument
			}
			if ( N > 0 ) {
				scond = maxnum( smin, SMLNUM ) / minnum( smax, BIGNUM );
			} else {
				scond = 1.0;
			}
		}
	}

	// Equilibrate if requested
	if ( equil ) {
		eq = zpoequ( N, A, strideA1, strideA2, offsetA, s, strideS, offsetS, scondOut, amax );

		if ( eq === 0 ) {
			// Equilibrate the matrix
			zlaqhe( uplo, N, A, strideA1, strideA2, offsetA, s, strideS, offsetS, scondOut[ 0 ], amax[ 0 ], equed );
			rcequ = ( equed[ 0 ] === 'yes' );
			if ( rcequ ) {
				scond = scondOut[ 0 ];
			}
		}
	}

	// Scale the right-hand side: B(i,j) = S(i) * B(i,j)
	if ( rcequ ) {
		Bv = reinterpret( B, 0 );
		sb1 = strideB1 * 2;
		sb2 = strideB2 * 2;
		oB = offsetB * 2;
		for ( j = 0; j < nrhs; j++ ) {
			db = oB + ( j * sb2 );
			for ( i = 0; i < N; i++ ) {
				si = s[ offsetS + ( i * strideS ) ];
				ia = db + ( i * sb1 );
				zr = Bv[ ia ];
				zi = Bv[ ia + 1 ];
				Bv[ ia ] = mixed.rmulRe( si, zr, zi );
				Bv[ ia + 1 ] = mixed.rmulIm( si, zr, zi );
			}
		}
	}

	if ( nofact || equil ) {
		// Copy A to AF and compute the Cholesky factorization
		zlacpy( uplo, N, N, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF );
		info = zpotrf( uplo, N, AF, strideAF1, strideAF2, offsetAF );

		if ( info > 0 ) {
			rcond[ 0 ] = 0.0;
			rcond[ 0 ] = 0.0;
			return info;
		}
	}

	// Compute the norm of the original matrix A
	const anorm = zlanhe( 'one-norm', uplo, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );

	// Compute the reciprocal of the condition number
	zpocon( uplo, N, AF, strideAF1, strideAF2, offsetAF, anorm, rcond, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork );

	// Copy B to X and solve the system
	zlacpy( 'all', N, nrhs, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX );
	zpotrs( uplo, N, nrhs, AF, strideAF1, strideAF2, offsetAF, X, strideX1, strideX2, offsetX );

	// Use iterative refinement to improve the computed solution
	zporfs( uplo, N, nrhs, A, strideA1, strideA2, offsetA, AF, strideAF1, strideAF2, offsetAF, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork );

	// Transform the solution matrix X to a solution of the original system
	if ( rcequ ) {
		Xv = reinterpret( X, 0 );
		sx1 = strideX1 * 2;
		sx2 = strideX2 * 2;
		oX = offsetX * 2;
		for ( j = 0; j < nrhs; j++ ) {
			dx = oX + ( j * sx2 );
			for ( i = 0; i < N; i++ ) {
				si = s[ offsetS + ( i * strideS ) ];
				ia = dx + ( i * sx1 );
				zr = Xv[ ia ];
				zi = Xv[ ia + 1 ];
				Xv[ ia ] = mixed.rmulRe( si, zr, zi );
				Xv[ ia + 1 ] = mixed.rmulIm( si, zr, zi );
			}
		}
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = FERR[ offsetFERR + ( j * strideFERR ) ] / scond;
		}
	}

	// Set INFO = N+1 if the matrix is singular to working precision
	info = 0;
	if ( rcond[ 0 ] < EPS ) {
		info = N + 1;
	}

	return info;
}


// EXPORTS //

export default zposvx;
