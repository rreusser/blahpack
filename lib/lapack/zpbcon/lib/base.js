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

import { reinterpret } from '../../../util.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import zlatbs from '../../zlatbs/lib/base.js';
import zdrscl from '../../zdrscl/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const SMLNUM = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZPBCON = new Int32Array( 3 );
const KASE_ZPBCON = new Int32Array( 1 );
const EST_ZPBCON = new Float64Array( 1 );
const SCALE = new Float64Array( 1 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {Float64Array} v - Float64 view
* @param {integer} idx - index of real part
* @returns {number} CABS1 value
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Estimates the reciprocal of the condition number of a complex Hermitian
* positive definite band matrix A using the Cholesky factorization
* A = Uᴴ·U or A = L·Lᴴ computed by zpbtrf.
*
* @private
* @param {MatrixTriangle} uplo - 'upper' if upper Cholesky factor, 'lower' if lower
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kd - number of superdiagonals (upper) or subdiagonals (lower)
* @param {Complex128Array} AB - Cholesky factorization from zpbtrf, (KD+1) by N
* @param {integer} strideAB1 - stride of the first dimension of `AB` (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for `AB` (complex elements)
* @param {number} anorm - the 1-norm (or infinity-norm) of the original matrix
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length 2*N
* @param {integer} strideWork - stride for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @param {Float64Array} RWORK - workspace array of length N
* @param {integer} strideRWork - stride for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @returns {integer} info - 0 if successful
*/
function zpbcon( uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, anorm, rcond, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let scalel, scaleu, ix;
	/** @type {('no'|'yes')} */
	let normin;

	const sw = strideWork;
	const upper = ( uplo === 'upper' );

	rcond[ 0 ] = 0.0;

	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm === 0.0 ) {
		return 0;
	}

	// Allocate state arrays for zlacn2
	const ISAVE = ISAVE_ZPBCON;
	ISAVE.fill( 0 );
	const KASE = KASE_ZPBCON;
	const EST = EST_ZPBCON;
	EST[ 0 ] = 0.0;
	const scale = SCALE;

	normin = 'no';
	KASE[ 0 ] = 0;
	const wv = reinterpret( WORK, 0 );

	// Estimate norm(inv(A)) using reverse communication with zlacn2
	while ( true ) {
		zlacn2( N,
			WORK, sw, offsetWork + ( N * sw ),  // v
			WORK, sw, offsetWork,                // x
			EST, KASE, ISAVE, 1, 0
		);

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		if ( upper ) {
			// A = U^H * U: solve U^H * y = x, then U * x = y
			zlatbs( 'upper', 'conjugate-transpose', 'non-unit', normin, N, kd,
				AB, strideAB1, strideAB2, offsetAB,
				WORK, sw, offsetWork,
				scale, RWORK, strideRWork, offsetRWork );
			scalel = scale[ 0 ];
			normin = 'yes';

			zlatbs( 'upper', 'no-transpose', 'non-unit', normin, N, kd,
				AB, strideAB1, strideAB2, offsetAB,
				WORK, sw, offsetWork,
				scale, RWORK, strideRWork, offsetRWork );
			scaleu = scale[ 0 ];
		} else {
			// A = L * L^H: solve L * y = x, then L^H * x = y
			zlatbs( 'lower', 'no-transpose', 'non-unit', normin, N, kd,
				AB, strideAB1, strideAB2, offsetAB,
				WORK, sw, offsetWork,
				scale, RWORK, strideRWork, offsetRWork );
			scalel = scale[ 0 ];
			normin = 'yes';

			zlatbs( 'lower', 'conjugate-transpose', 'non-unit', normin, N, kd,
				AB, strideAB1, strideAB2, offsetAB,
				WORK, sw, offsetWork,
				scale, RWORK, strideRWork, offsetRWork );
			scaleu = scale[ 0 ];
		}

		// Combine scaling
		scale[ 0 ] = scalel * scaleu;
		if ( scale[ 0 ] !== 1.0 ) {
			ix = izamax( N, WORK, sw, offsetWork );
			if ( scale[ 0 ] < cabs1( wv, ( offsetWork + ( ix * sw ) ) * 2 ) * SMLNUM || scale[ 0 ] === 0.0 ) {
				// Estimate would overflow; bail out
				// Fortran GO TO 20 skips the RCOND computation: rcond stays 0.
				return 0;
			}
			zdrscl( N, scale[ 0 ], WORK, sw, offsetWork );
		}
	}

	// Compute rcond
	const ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
	}

	return 0;
}


// EXPORTS //

export default zpbcon;
