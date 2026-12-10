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
import zsptrs from '../../zsptrs/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZSPCON = new Int32Array( 3 );
const KASE_ZSPCON = new Int32Array( 1 );
const EST_ZSPCON = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number of a complex symmetric matrix in packed storage.
*
* The routine uses the factorization A = U·D·Uᵀ or A = L·D·Lᵀ computed by
* zsptrf. An estimate is obtained for norm(inv(A)), and the reciprocal of the
* condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
*
* IPIV uses the same 0-based convention as zsptrf:
*
* -   `IPIV[k]` >= 0: 1x1 pivot, row k was interchanged with row `IPIV[k]`
* -   `IPIV[k]` < 0: 2x2 pivot, `IPIV[k]` = ~kp (bitwise NOT of 0-based index)
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangle is stored
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} AP - factored packed matrix from zsptrf
* @param {integer} strideAP - stride for AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (in complex elements)
* @param {Int32Array} IPIV - pivot indices from zsptrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - starting index for IPIV
* @param {number} anorm - the 1-norm of the original matrix A
* @param {Float64Array} rcond - output array where rcond[0] is the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length at least 2*N (in complex elements)
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @returns {integer} info - 0 if successful
*/
function zspcon( uplo, N, AP, strideAP, offsetAP, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork ) {
	let ip, ia, i;

	const sw = strideWork;
	const sap = strideAP;
	const ow = offsetWork;
	const upper = ( uplo === 'upper' );

	rcond[ 0 ] = 0.0;

	// Quick return if possible...
	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm <= 0.0 ) {
		return 0;
	}

	// Check that the diagonal matrix D is nonsingular. For 1x1 pivots (IPIV[i] >= 0), check if AP(ip) == 0+0i...
	const APv = reinterpret( AP, 0 );
	if ( upper ) {
		// Upper packed: diagonal A(i,i) at packed position N*(N+1)/2 - 1 for i=N-1, decrementing by (i+1)
		ip = ( N * ( N + 1 ) / 2 ) - 1;
		for ( i = N - 1; i >= 0; i-- ) {
			if ( IPIV[ offsetIPIV + ( i * strideIPIV ) ] >= 0 ) {
				ia = ( offsetAP + ( ip * sap ) ) * 2;
				if ( APv[ ia ] === 0.0 && APv[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
			ip -= ( i + 1 );
		}
	} else {
		// Lower packed: diagonal A(i,i) at packed position 0 for i=0, incrementing by (N-i)
		ip = 0;
		for ( i = 0; i < N; i++ ) {
			if ( IPIV[ offsetIPIV + ( i * strideIPIV ) ] >= 0 ) {
				ia = ( offsetAP + ( ip * sap ) ) * 2;
				if ( APv[ ia ] === 0.0 && APv[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
			ip += N - i;
		}
	}

	// Estimate the 1-norm of the inverse using reverse communication. zlacn2 uses V = WORK[N..2N-1] and X = WORK[0..N-1] (complex elements)...
	const ISAVE = ISAVE_ZSPCON;
	ISAVE.fill( 0 );
	const KASE = KASE_ZSPCON;
	const EST = EST_ZSPCON;
	EST[ 0 ] = 0.0;

	KASE[ 0 ] = 0;
	while ( true ) {
		zlacn2( N, WORK, sw, ow + ( N * sw ), WORK, sw, ow, EST, KASE, ISAVE, 1, 0 );

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		// Solve A*X = B where B is WORK[0..N-1] treated as N-by-1...
		zsptrs( uplo, N, 1, AP, sap, offsetAP, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, ow );
	}

	// Compute the estimate of the reciprocal condition number...
	const ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
	}

	return 0;
}


// EXPORTS //

export default zspcon;
