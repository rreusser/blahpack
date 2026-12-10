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

import daxpy from '../../../blas/daxpy/lib/base.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dlacn2 from '../../dlacn2/lib/base.js';
import dlatbs from '../../dlatbs/lib/base.js';
import drscl from '../../drscl/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';


// VARIABLES //

const SMLNUM = 2.2250738585072014e-308; // DLAMCH('S')

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_DGBCON = new Int32Array( 3 );
const KASE_DGBCON = new Int32Array( 1 );
const EST_DGBCON = new Float64Array( 1 );
const SCALE = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number of a general band matrix A
* in either the 1-norm or the infinity-norm, using the LU factorization
* computed by dgbtrf.
*
* @private
* @param {('one-norm'|'inf-norm')} norm - 'one-norm' for 1-norm, 'inf-norm' for infinity-norm
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @param {Float64Array} AB - LU factorization from dgbtrf, (2*KL+KU+1) by N
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Int32Array} IPIV - pivot indices from dgbtrf (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {number} anorm - the 1-norm or infinity-norm of the original matrix
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Float64Array} WORK - workspace array of length 3*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace array of length N
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} info - 0 if successful
*/
function dgbcon( norm, N, kl, ku, AB, strideAB1, strideAB2, offsetAB, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let ainvnm, kase1, bail, lm, jp, ix, t, j;
	/** @type {('no'|'yes')} */
	let normin;

	const sw = strideWork;
	const si = strideIPIV;
	const sa1 = strideAB1;
	const sa2 = strideAB2;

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

	// Allocate state arrays for dlacn2
	const ISAVE = ISAVE_DGBCON;
	ISAVE.fill( 0 );
	const KASE = KASE_DGBCON;
	const EST = EST_DGBCON;
	EST[ 0 ] = 0.0;
	const scale = SCALE;

	ainvnm = 0.0;
	normin = 'no';
	if ( onenrm ) {
		kase1 = 1;
	} else {
		kase1 = 2;
	}

	// KD is the row index (0-based) of the main diagonal in dgbtrf banded storage
	// In Fortran: KD = KL + KU + 1 (1-based row), so 0-based = kl + ku
	const kd = kl + ku;

	// LNOTI: do we have subdiagonal multipliers?
	const lnoti = ( kl > 0 );

	KASE[ 0 ] = 0;

	// Reverse-communication loop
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

			// Apply L: forward elimination with pivots
			if ( lnoti ) {
				for ( j = 0; j < N - 1; j++ ) {
					lm = Math.min( kl, N - j - 1 );

					// IPIV is 0-based in JS
					jp = IPIV[ offsetIPIV + (j * si) ];
					t = WORK[ offsetWork + (jp * sw) ];
					if ( jp !== j ) {
						WORK[ offsetWork + (jp * sw) ] = WORK[ offsetWork + (j * sw) ];
						WORK[ offsetWork + (j * sw) ] = t;
					}
					// Fortran: AB(KD+1, J) with KD = KL+KU+1 (1-based row KL+KU+2); here kd = kl+ku is the 0-based diagonal row, so the L multipliers start at row kd+1
					daxpy( lm, -t, AB, sa1, offsetAB + ((kd + 1) * sa1) + (j * sa2), WORK, sw, offsetWork + ((j + 1) * sw) );
				}
			}

			// Solve U*x = y using dlatbs
			// The upper triangular band has bandwidth KL+KU
			dlatbs( 'upper', 'no-transpose', 'non-unit', normin, N, kl + ku, AB, sa1, sa2, offsetAB, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((2 * N) * sw) );
		} else {
			// Multiply by inv(U^T), then inv(L^T)

			// Solve U^T*x = y using dlatbs
			dlatbs( 'upper', 'transpose', 'non-unit', normin, N, kl + ku, AB, sa1, sa2, offsetAB, WORK, sw, offsetWork, scale, WORK, sw, offsetWork + ((2 * N) * sw) );

			// Apply L^T: backward elimination with pivots
			if ( lnoti ) {
				for ( j = N - 2; j >= 0; j-- ) {
					lm = Math.min( kl, N - j - 1 );
					WORK[ offsetWork + (j * sw) ] -= ddot( lm, AB, sa1, offsetAB + ((kd + 1) * sa1) + (j * sa2), WORK, sw, offsetWork + ((j + 1) * sw) );
					jp = IPIV[ offsetIPIV + (j * si) ];
					if ( jp !== j ) {
						t = WORK[ offsetWork + (jp * sw) ];
						WORK[ offsetWork + (jp * sw) ] = WORK[ offsetWork + (j * sw) ];
						WORK[ offsetWork + (j * sw) ] = t;
					}
				}
			}
		}

		// Combine scaling
		normin = 'yes';
		if ( scale[ 0 ] !== 1.0 ) {
			ix = idamax( N, WORK, sw, offsetWork );
			if ( scale[ 0 ] < Math.abs( WORK[ offsetWork + (ix * sw) ] ) * SMLNUM || scale[ 0 ] === 0.0 ) {
				bail = true;
				break;
			}
			drscl( N, scale[ 0 ], WORK, sw, offsetWork );
		}
	}

	if ( !bail ) {
		ainvnm = EST[ 0 ];
		if ( ainvnm !== 0.0 ) {
			rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
		}
	}

	return 0;
}


// EXPORTS //

export default dgbcon;
