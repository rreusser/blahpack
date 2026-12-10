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
import zsytrsRook from '../../zsytrs_rook/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZSYCON_ROOK = new Int32Array( 3 );
const KASE_ZSYCON_ROOK = new Int32Array( 1 );
const EST_ZSYCON_ROOK = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number (in the 1-norm) of a complex symmetric matrix `A` using the factorization `A = U*D*U^T` or `A = L*D*L^T` computed by `zsytrf_rook`.
*
* An estimate is obtained for `norm(inv(A))`, and the reciprocal of the condition number is computed as `RCOND = 1 / (ANORM * norm(inv(A)))`.
*
* IPIV uses the same 0-based convention as `zsytrf_rook`:
*
* -   `IPIV[k]` >= 0: 1x1 pivot, row k was interchanged with row `IPIV[k]`
* -   `IPIV[k]` < 0: 2x2 pivot, `IPIV[k]` = ~kp (bitwise NOT of 0-based index)
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`, must match the factorization
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {Complex128Array} A - factored matrix from `zsytrf_rook`
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from `zsytrf_rook` (0-based)
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {number} anorm - the 1-norm of the original matrix `A`
* @param {Float64Array} rcond - output: `rcond[0]` receives the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length at least `2*N`
* @param {integer} strideWork - stride for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @returns {integer} `info` - 0 if successful
*/
function zsyconRook( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork ) {
	let ia, i;

	const sw = strideWork;
	const upper = ( uplo === 'upper' );

	rcond[ 0 ] = 0.0;

	// Quick return if possible
	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm <= 0.0 ) {
		return 0;
	}

	// Check that the diagonal matrix D is nonsingular.
	// For 1x1 pivots (IPIV[i] >= 0), check if A(i,i) == 0+0i.
	const Av = reinterpret( A, 0 );
	if ( upper ) {
		for ( i = N - 1; i >= 0; i-- ) {
			if ( IPIV[ offsetIPIV + (i * strideIPIV) ] >= 0 ) {
				ia = ( offsetA + (i * strideA1) + (i * strideA2) ) * 2;
				if ( Av[ ia ] === 0.0 && Av[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
		}
	} else {
		for ( i = 0; i < N; i++ ) {
			if ( IPIV[ offsetIPIV + (i * strideIPIV) ] >= 0 ) {
				ia = ( offsetA + (i * strideA1) + (i * strideA2) ) * 2;
				if ( Av[ ia ] === 0.0 && Av[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
		}
	}

	// Estimate the 1-norm of the inverse using reverse communication.
	const ISAVE = ISAVE_ZSYCON_ROOK;
	ISAVE.fill( 0 );
	const KASE = KASE_ZSYCON_ROOK;
	const EST = EST_ZSYCON_ROOK;
	EST[ 0 ] = 0.0;

	KASE[ 0 ] = 0;

	// zlacn2 layout: V = WORK[N..2N-1] (scratch), X = WORK[0..N-1] (in/out)
	while ( true ) {
		zlacn2( N, WORK, sw, offsetWork + (N * sw), WORK, sw, offsetWork, EST, KASE, ISAVE, 1, 0 );

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		// Multiply by inv(L*D*L^T) or inv(U*D*U^T) using rook-pivoted solve.
		zsytrsRook( uplo, N, 1, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, offsetWork );
	}

	// Compute the estimate of the reciprocal condition number.
	const ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
	}

	return 0;
}


// EXPORTS //

export default zsyconRook;
