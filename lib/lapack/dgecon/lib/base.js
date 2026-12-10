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

import dlacn2 from '../../dlacn2/lib/base.js';
import dlatrs from '../../dlatrs/lib/base.js';
import drscl from '../../drscl/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';


// VARIABLES //

const SMLNUM = 2.2250738585072014e-308; // DLAMCH('S')
const HUGEVAL = 1.7976931348623157e+308; // DLAMCH('Overflow')

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_DGECON = new Int32Array( 3 );
const KASE_DGECON = new Int32Array( 1 );
const EST_DGECON = new Float64Array( 1 );
const SCALE = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number of a general real matrix A
* in either the 1-norm or the infinity-norm, using the LU factorization
* computed by dgetrf.
*
* An estimate is obtained for norm(inv(A)), and the reciprocal of the
* condition number is computed as RCOND = 1 / ( norm(A) * norm(inv(A)) ).
*
* @private
* @param {('one-norm'|'inf-norm')} norm - `'one-norm'` or `'inf-norm'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Float64Array} A - LU factorization from dgetrf, N-by-N
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {number} anorm - the 1-norm or infinity-norm of the original matrix
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Float64Array} WORK - workspace array of length 4*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace array of length N
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} info - 0 if successful
*/
function dgecon( norm, N, A, strideA1, strideA2, offsetA, anorm, rcond, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let ainvnm, kase1, bail, sl, su, ix;
	/** @type {('no'|'yes')} */
	let normin;

	const sw = strideWork;

	// Determine norm type
	const onenrm = ( norm === 'one-norm' );

	rcond[ 0 ] = 0.0;

	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm === 0.0 ) {
		return 0;
	}
	if ( anorm !== anorm ) { // NaN check (DISNAN)
		rcond[ 0 ] = anorm;
		return -5;
	}
	if ( anorm > HUGEVAL ) {
		return -5;
	}

	// Allocate state arrays for dlacn2
	const ISAVE = ISAVE_DGECON;
	ISAVE.fill( 0 );
	const KASE = KASE_DGECON;
	const EST = EST_DGECON;
	EST[ 0 ] = 0.0;
	const scale = SCALE;

	ainvnm = 0.0;
	normin = 'no';
	if ( onenrm ) {
		kase1 = 1;
	} else {
		kase1 = 2;
	}

	KASE[ 0 ] = 0;

	// dlacn2 uses V = WORK[N..2N-1], X = WORK[0..N-1], ISGN = IWORK[0..N-1]

	// Dlatrs uses CNORM stored at WORK[2N..3N-1] and WORK[3N..4N-1] for lower/upper

	// Reverse-communication loop (Fortran labels 10/20)

	// bail is set to true when scale overflow would occur (GO TO 20 in Fortran),

	// Which skips the rcond computation entirely.
	bail = false;

	while ( true ) {
		dlacn2( N, WORK, sw, offsetWork + (N * sw), // v
			WORK, sw, offsetWork, // x
			IWORK, strideIWork, offsetIWork, // isgn
			EST, KASE, ISAVE, 1, 0);

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		if ( KASE[ 0 ] === kase1 ) {
			// Multiply by inv(L), then inv(U)
			dlatrs( 'lower', 'no-transpose', 'unit', normin, N, A, strideA1, strideA2, offsetA, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((2 * N) * sw));
			sl = scale[ 0 ];

			dlatrs( 'upper', 'no-transpose', 'non-unit', normin, N, A, strideA1, strideA2, offsetA, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((3 * N) * sw));
			su = scale[ 0 ];
		} else {
			// Multiply by inv(U^T), then inv(L^T)
			dlatrs( 'upper', 'transpose', 'non-unit', normin, N, A, strideA1, strideA2, offsetA, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((3 * N) * sw));
			su = scale[ 0 ];

			dlatrs( 'lower', 'transpose', 'unit', normin, N, A, strideA1, strideA2, offsetA, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((2 * N) * sw));
			sl = scale[ 0 ];
		}

		// Combine scaling: divide X by 1/(SL*SU) if doing so will not cause overflow
		scale[ 0 ] = sl * su;
		normin = 'yes';
		if ( scale[ 0 ] !== 1.0 ) {
			ix = idamax( N, WORK, sw, offsetWork );
			if ( scale[ 0 ] < Math.abs( WORK[ offsetWork + (ix * sw) ] ) * SMLNUM || scale[ 0 ] === 0.0 ) {
				// Estimate would overflow; bail out (GO TO 20)
				bail = true;
				break;
			}
			drscl( N, scale[ 0 ], WORK, sw, offsetWork );
		}
	}

	if ( !bail ) {
		// Compute the estimate of the reciprocal condition number
		ainvnm = EST[ 0 ];
		if ( ainvnm !== 0.0 ) {
			rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
		} else {
			return 1;
		}

		// Check for NaN or overflow in rcond
		if ( rcond[ 0 ] !== rcond[ 0 ] || rcond[ 0 ] > HUGEVAL ) {
			return 1;
		}
	}

	return 0;
}


// EXPORTS //

export default dgecon;
