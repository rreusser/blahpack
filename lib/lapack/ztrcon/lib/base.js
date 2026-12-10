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

import { reinterpret } from '../../../util.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import zlatrs from '../../zlatrs/lib/base.js';
import zdrscl from '../../zdrscl/lib/base.js';
import zlantr from '../../zlantr/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';


// VARIABLES //

const SMLNUM = 2.2250738585072014e-308; // DLAMCH('S')

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZTRCON = new Int32Array( 1 );
const EST_ZTRCON = new Float64Array( 1 );
const ISAVE_ZTRCON = new Int32Array( 3 );
const SCALE = new Float64Array( 1 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {Float64Array} v - Float64 view of complex array
* @param {integer} idx - index of real part
* @returns {number} CABS1 value
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Estimates the reciprocal of the condition number of a triangular complex matrix A
* in either the 1-norm or the infinity-norm.
*
* The norm of A is computed and an estimate is obtained for norm(inv(A)),
* then the reciprocal of the condition number is computed as:
*   RCOND = 1 / ( norm(A) * norm(inv(A)) )
*
* @private
* @param {('one-norm'|'inf-norm')} norm - norm type: 'one-norm' or 'inf-norm'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {DiagonalType} diag - 'unit' or 'non-unit'
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - input triangular matrix
* @param {integer} strideA1 - stride of the first dimension of `A` (complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (complex elements)
* @param {Float64Array} RCOND - output array of length 1; RCOND[0] receives the reciprocal condition number
* @param {Complex128Array} WORK - workspace of length 2*N (complex elements)
* @param {integer} strideWork - stride for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @param {Float64Array} RWORK - workspace of length N (real)
* @param {integer} strideRWork - stride for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @returns {integer} info - 0 if successful
*/
function ztrcon( norm, uplo, diag, N, A, strideA1, strideA2, offsetA, RCOND, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let ainvnm, xnorm, scale, kase1, ISAVE, KASE, EST, xv, sw, ow, ix;
	/** @type {('no'|'yes')} */
	let normin;

	// Map long-form strings for zlantr which expects 'U'/'L' and 'U'/'N'

	// Quick return if possible
	if ( N === 0 ) {
		RCOND[ 0 ] = 1.0;
		return 0;
	}

	RCOND[ 0 ] = 0.0;
	const smlnum = SMLNUM * Math.max( 1, N );

	// Determine norm type
	const onenrm = ( norm === 'one-norm' );
	const upper = ( uplo === 'upper' );

	const zlantrUplo = ( upper ) ? 'upper' : 'lower';
	const zlantrDiag = ( diag === 'unit' ) ? 'unit' : 'non-unit';

	// Compute norm of A
	const anorm = zlantr( norm, zlantrUplo, zlantrDiag, N, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );

	// Continue only if anorm > 0
	if ( anorm > 0.0 ) {
		sw = strideWork;
		ow = offsetWork;

		ainvnm = 0.0;
		normin = 'no';
		if ( onenrm ) {
			kase1 = 1;
		} else {
			kase1 = 2;
		}

		// Allocate state arrays for zlacn2
		KASE = KASE_ZTRCON;
		EST = EST_ZTRCON;
		EST[ 0 ] = 0.0;
		ISAVE = ISAVE_ZTRCON;
		ISAVE.fill( 0 );
		scale = SCALE;
		scale[ 0 ] = 0.0;

		KASE[ 0 ] = 0;

		xv = reinterpret( WORK, 0 );

		// Reverse communication loop
		while ( true ) {
			zlacn2( N,
				WORK, sw, ow + ( N * sw ), // v
				WORK, sw, ow, // x
				EST, KASE, ISAVE, 1, 0
			);

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === kase1 ) {
				// Multiply by inv(A): solve A*x = b
				zlatrs( uplo, 'no-transpose', diag, normin, N, A, strideA1, strideA2, offsetA,
					WORK, sw, ow,
					scale, RWORK, strideRWork, offsetRWork
				);
			} else {
				// Multiply by inv(A^H): solve A^H*x = b
				zlatrs( uplo, 'conjugate-transpose', diag, normin, N, A, strideA1, strideA2, offsetA,
					WORK, sw, ow,
					scale, RWORK, strideRWork, offsetRWork
				);
			}
			normin = 'yes';

			// Multiply by 1/SCALE if doing so will not cause overflow
			if ( scale[ 0 ] !== 1.0 ) {
				ix = izamax( N, WORK, sw, ow );
				xnorm = cabs1( xv, ( ow + ( ix * sw ) ) * 2 );
				if ( scale[ 0 ] < xnorm * smlnum || scale[ 0 ] === 0.0 ) {
					return 0;
				}
				zdrscl( N, scale[ 0 ], WORK, sw, ow );
			}
		}

		ainvnm = EST[ 0 ];

		// Compute the estimate of the reciprocal condition number
		if ( ainvnm !== 0.0 ) {
			RCOND[ 0 ] = ( 1.0 / anorm ) / ainvnm;
		}
	}

	return 0;
}


// EXPORTS //

export default ztrcon;
