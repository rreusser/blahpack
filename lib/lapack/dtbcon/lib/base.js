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

import dlamch from '../../dlamch/lib/base.js';
import dlantb from '../../dlantb/lib/base.js';
import dlacn2 from '../../dlacn2/lib/base.js';
import dlatbs from '../../dlatbs/lib/base.js';
import drscl from '../../drscl/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';


// VARIABLES //

const SMLNUM = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_DTBCON = new Int32Array( 1 );
const EST_DTBCON = new Float64Array( 1 );
const ISAVE_DTBCON = new Int32Array( 3 );
const SCALE = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number of a real triangular band matrix A, in either the 1-norm or the infinity-norm.
*
* The norm of A is computed and an estimate is obtained for norm(inv(A)),
* then the reciprocal of the condition number is computed as
* RCOND = 1 / ( norm(A) * norm(inv(A)) ).
*
* @private
* @param {('one-norm'|'inf-norm')} norm - norm type: 'one-norm' or 'inf-norm'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {DiagonalType} diag - 'unit' or 'non-unit'
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} kd - number of superdiagonals (upper) or subdiagonals (lower)
* @param {Float64Array} AB - triangular band matrix in band storage, (KD+1) rows by N columns
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} rcond - output array of length 1; rcond[0] receives the reciprocal condition number
* @param {Float64Array} WORK - workspace array of length at least 3*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace array of length at least N
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} info - 0 if successful
*/
function dtbcon( norm, uplo, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, rcond, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let ainvnm, xnorm, scale, kase1, ISAVE, KASE, EST, ix, sw, ow;
	/** @type {('no'|'yes')} */
	let normin;

	// Quick return if possible
	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}

	rcond[ 0 ] = 0.0;
	const smlnum = SMLNUM * Math.max( 1, N );

	// Determine norm type
	const onenrm = ( norm === 'one-norm' );

	// Compute the norm of the triangular band matrix A
	const anorm = dlantb( norm, uplo, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, strideWork, offsetWork );

	// Continue only if anorm > 0
	if ( anorm > 0.0 ) {
		// Estimate the norm of the inverse of A using dlacn2 reverse communication.

		// WORK layout (using contiguous stride=1 workspace):
		//   WORK[offsetWork .. offsetWork + N-1]       = x (dlacn2 x vector, also dlatbs RHS)
		//   WORK[offsetWork + N .. offsetWork + 2N-1]  = v (dlacn2 v/workspace)
		//   WORK[offsetWork + 2N .. offsetWork + 3N-1] = CNORM (dlatbs column norms)

		// IWORK[offsetIWork .. offsetIWork + N-1] = ISGN (dlacn2 sign array)

		sw = strideWork;
		ow = offsetWork;

		ainvnm = 0.0;
		normin = 'no';
		if ( onenrm ) {
			kase1 = 1;
		} else {
			kase1 = 2;
		}

		// Allocate state arrays for dlacn2
		KASE = KASE_DTBCON;
		EST = EST_DTBCON;
		EST[ 0 ] = 0.0;
		ISAVE = ISAVE_DTBCON;
		ISAVE.fill( 0 );
		scale = SCALE;
		scale[ 0 ] = 0.0;

		KASE[ 0 ] = 0;

		// Reverse communication loop
		while ( true ) {
			// dlacn2( N, v, strideV, offsetV, x, strideX, offsetX, ISGN, strideISGN, offsetISGN, EST, KASE, ISAVE, strideISAVE, offsetISAVE )
			dlacn2( N, WORK, sw, ow + ( N * sw ), WORK, sw, ow, IWORK, strideIWork, offsetIWork, EST, KASE, ISAVE, 1, 0 );

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === kase1 ) {
				// Multiply by inv(A)
				dlatbs( uplo, 'no-transpose', diag, normin, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, sw, ow, scale, WORK, sw, ow + ( 2 * N * sw ) );
			} else {
				// Multiply by inv(A^T)
				dlatbs( uplo, 'transpose', diag, normin, N, kd, AB, strideAB1, strideAB2, offsetAB, WORK, sw, ow, scale, WORK, sw, ow + ( 2 * N * sw ) );
			}
			normin = 'yes';

			// Multiply by 1/SCALE if doing so will not cause overflow
			if ( scale[ 0 ] !== 1.0 ) {
				ix = idamax( N, WORK, sw, ow );
				xnorm = Math.abs( WORK[ ow + ( ix * sw ) ] );
				if ( scale[ 0 ] < xnorm * smlnum || scale[ 0 ] === 0.0 ) {
					return 0;
				}
				drscl( N, scale[ 0 ], WORK, sw, ow );
			}
		}

		ainvnm = EST[ 0 ];

		// Compute the estimate of the reciprocal condition number
		if ( ainvnm !== 0.0 ) {
			rcond[ 0 ] = ( 1.0 / anorm ) / ainvnm;
		}
	}

	return 0;
}


// EXPORTS //

export default dtbcon;
