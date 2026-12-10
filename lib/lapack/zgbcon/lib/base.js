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
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import zlatbs from '../../zlatbs/lib/base.js';
import zdrscl from '../../zdrscl/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const SMLNUM = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZGBCON = new Int32Array( 3 );
const KASE_ZGBCON = new Int32Array( 1 );
const EST_ZGBCON = new Float64Array( 1 );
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
* Estimates the reciprocal of the condition number of a complex general band
* matrix A, in either the 1-norm or the infinity-norm, using the LU
* factorization computed by zgbtrf.
*
* @private
* @param {('one-norm'|'inf-norm')} norm - 'one-norm' for 1-norm, 'inf-norm' for infinity-norm
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @param {Complex128Array} AB - LU factorization from zgbtrf, (2*KL+KU+1) by N
* @param {integer} strideAB1 - stride of the first dimension of `AB` (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for `AB` (complex elements)
* @param {Int32Array} IPIV - pivot indices from zgbtrf (0-based)
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {number} anorm - the 1-norm or infinity-norm of the original matrix
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length 2*N
* @param {integer} strideWork - stride for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @param {Float64Array} RWORK - workspace array of length N
* @param {integer} strideRWork - stride for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @returns {integer} info - 0 if successful
*/
function zgbcon( norm, N, kl, ku, AB, strideAB1, strideAB2, offsetAB, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let ainvnm, kase1, bail, dotR, dotI, lm, jp, ix, pw, tr, ti, j;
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

	// Allocate state arrays for zlacn2
	const ISAVE = ISAVE_ZGBCON;
	ISAVE.fill( 0 );
	const KASE = KASE_ZGBCON;
	const EST = EST_ZGBCON;
	EST[ 0 ] = 0.0;
	const scale = SCALE;

	ainvnm = 0.0;
	normin = 'no';
	if ( onenrm ) {
		kase1 = 1;
	} else {
		kase1 = 2;
	}

	// KD is the row index (complex elements) of the main diagonal in zgbtrf banded storage
	const kd = kl + ku;

	// LNOTI: do we have subdiagonal multipliers?
	const lnoti = ( kl > 0 );

	KASE[ 0 ] = 0;
	const wv = reinterpret( WORK, 0 );

	// Reverse-communication loop
	bail = false;

	while ( true ) {
		zlacn2( N, WORK, sw, offsetWork + ( N * sw ),  // v
			WORK, sw, offsetWork,                // x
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
					jp = IPIV[ offsetIPIV + ( j * si ) ];

					// T = WORK(jp) - read from Float64 view
					pw = ( offsetWork + ( jp * sw ) ) * 2;
					tr = wv[ pw ];
					ti = wv[ pw + 1 ];
					if ( jp !== j ) {
						// Swap WORK(jp) and WORK(j)
						wv[ pw ] = wv[ ( offsetWork + ( j * sw ) ) * 2 ];
						wv[ pw + 1 ] = wv[ ( offsetWork + ( j * sw ) ) * 2 + 1 ];
						wv[ ( offsetWork + ( j * sw ) ) * 2 ] = tr;
						wv[ ( offsetWork + ( j * sw ) ) * 2 + 1 ] = ti;
					}
					// ZAXPY(lm, -t, AB(KD+1,j), 1, WORK(j+1), 1)
					SCALAR.re = -tr;
					SCALAR.im = -ti;
					zaxpy( lm, SCALAR, AB, sa1, offsetAB + ( ( kd + 1 ) * sa1 ) + ( j * sa2 ), WORK, sw, offsetWork + ( ( j + 1 ) * sw ) );
				}
			}

			// Solve U*x = y using zlatbs
			zlatbs( 'upper', 'no-transpose', 'non-unit', normin, N, kl + ku, AB, sa1, sa2, offsetAB, WORK, sw, offsetWork, scale, RWORK, strideRWork, offsetRWork );
		} else {
			// Multiply by inv(U^H), then inv(L^H)

			// Solve U^H*x = y using zlatbs
			zlatbs( 'upper', 'conjugate-transpose', 'non-unit', normin, N, kl + ku, AB, sa1, sa2, offsetAB, WORK, sw, offsetWork, scale, RWORK, strideRWork, offsetRWork );

			// Apply L^H: backward elimination with pivots
			if ( lnoti ) {
				for ( j = N - 2; j >= 0; j-- ) {
					lm = Math.min( kl, N - j - 1 );

					// WORK(j) -= ZDOTC(lm, AB(KD+1,j), 1, WORK(j+1), 1)
					zdotcAssign( lm, AB, sa1, offsetAB + ( ( kd + 1 ) * sa1 ) + ( j * sa2 ), WORK, sw, offsetWork + ( ( j + 1 ) * sw ), DOT, 0 );
					dotR = DOT[ 0 ];
					dotI = DOT[ 1 ];
					pw = ( offsetWork + ( j * sw ) ) * 2;
					wv[ pw ] -= dotR;
					wv[ pw + 1 ] -= dotI;
					jp = IPIV[ offsetIPIV + ( j * si ) ];
					if ( jp !== j ) {
						pw = ( offsetWork + ( jp * sw ) ) * 2;
						tr = wv[ pw ];
						ti = wv[ pw + 1 ];
						wv[ pw ] = wv[ ( offsetWork + ( j * sw ) ) * 2 ];
						wv[ pw + 1 ] = wv[ ( offsetWork + ( j * sw ) ) * 2 + 1 ];
						wv[ ( offsetWork + ( j * sw ) ) * 2 ] = tr;
						wv[ ( offsetWork + ( j * sw ) ) * 2 + 1 ] = ti;
					}
				}
			}
		}

		// Combine scaling
		normin = 'yes';
		if ( scale[ 0 ] !== 1.0 ) {
			ix = izamax( N, WORK, sw, offsetWork );
			if ( scale[ 0 ] < cabs1( wv, ( offsetWork + ( ix * sw ) ) * 2 ) * SMLNUM || scale[ 0 ] === 0.0 ) {
				bail = true;
				break;
			}
			zdrscl( N, scale[ 0 ], WORK, sw, offsetWork );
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

export default zgbcon;
