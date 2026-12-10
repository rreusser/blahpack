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
import zgttrs from '../../zgttrs/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZGTCON = new Int32Array( 3 );
const KASE_ZGTCON = new Int32Array( 1 );
const EST_ZGTCON = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number of a complex general
* tridiagonal matrix A, in either the 1-norm or the infinity-norm, using
* the LU factorization computed by zgttrf.
*
* An estimate is obtained for norm(inv(A)), and the reciprocal of the
* condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
*
* @private
* @param {('one-norm'|'inf-norm')} norm - 'one-norm' for 1-norm, 'inf-norm' for infinity-norm
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} DL - multipliers from zgttrf (length N-1)
* @param {integer} strideDL - stride for DL (complex elements)
* @param {NonNegativeInteger} offsetDL - starting index for DL (complex elements)
* @param {Complex128Array} d - diagonal of U from zgttrf (length N)
* @param {integer} strideD - stride for d (complex elements)
* @param {NonNegativeInteger} offsetD - starting index for d (complex elements)
* @param {Complex128Array} DU - first superdiagonal of U from zgttrf (length N-1)
* @param {integer} strideDU - stride for DU (complex elements)
* @param {NonNegativeInteger} offsetDU - starting index for DU (complex elements)
* @param {Complex128Array} DU2 - second superdiagonal of U from zgttrf (length N-2)
* @param {integer} strideDU2 - stride for DU2 (complex elements)
* @param {NonNegativeInteger} offsetDU2 - starting index for DU2 (complex elements)
* @param {Int32Array} IPIV - pivot indices from zgttrf (0-based, length N)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - starting index for IPIV
* @param {number} anorm - the 1-norm or infinity-norm of the original matrix
* @param {Float64Array} rcond - out: rcond[0] is the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length at least 2*N
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @returns {integer} info - 0 if successful
*/
function zgtcon( norm, N, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork ) {
	let ainvnm, kase1, pd, i;

	const sw = strideWork;
	const sd = strideD * 2;

	const onenrm = ( norm === 'one-norm' );

	rcond[ 0 ] = 0.0;

	// Quick return if possible
	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm === 0.0 ) {
		return 0;
	}

	// Check that none of the diagonal elements of U are zero
	const dv = reinterpret( d, 0 );
	pd = offsetD * 2;
	for ( i = 0; i < N; i++ ) {
		if ( dv[ pd ] === 0.0 && dv[ pd + 1 ] === 0.0 ) {
			return 0;
		}
		pd += sd;
	}

	ainvnm = 0.0;
	if ( onenrm ) {
		kase1 = 1;
	} else {
		kase1 = 2;
	}

	// Allocate state arrays for zlacn2
	const ISAVE = ISAVE_ZGTCON;
	ISAVE.fill( 0 );
	const KASE = KASE_ZGTCON;
	const EST = EST_ZGTCON;
	EST[ 0 ] = 0.0;

	KASE[ 0 ] = 0;

	// Reverse-communication loop

	// zlacn2 uses V = WORK[N..2N-1], X = WORK[0..N-1] (complex element offsets)
	while ( true ) {
		zlacn2( N, WORK, sw, offsetWork + ( N * sw ),  // V
			WORK, sw, offsetWork,                // X
			EST, KASE, ISAVE, 1, 0);

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		if ( KASE[ 0 ] === kase1 ) {
			// Multiply by inv(A): solve A*x = b (no transpose)
			zgttrs( 'no-transpose', N, 1, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, offsetWork );
		} else {
			// Multiply by inv(A^H): solve A^H*x = b (conjugate transpose)
			zgttrs( 'conjugate-transpose', N, 1, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, offsetWork );
		}
	}

	// Compute the estimate of the reciprocal condition number.
	ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
	}

	return 0;
}


// EXPORTS //

export default zgtcon;
