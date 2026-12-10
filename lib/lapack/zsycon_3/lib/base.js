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
import zlacn2 from './../../zlacn2/lib/base.js';
import zsytrs3 from './../../zsytrs_3/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZSYCON3 = new Int32Array( 3 );
const KASE_ZSYCON3 = new Int32Array( 1 );
const EST_ZSYCON3 = new Float64Array( 1 );


// MAIN //

/**
* Estimates the reciprocal of the condition number (in the 1-norm) of a complex symmetric matrix `A` using the factorization `A = P*U*D*U^T*P^T` or `A = P*L*D*L^T*P^T` computed by `zsytrf_rk`.
*
* An estimate is obtained for `norm(inv(A))`, and the reciprocal of the condition number is computed as `RCOND = 1 / (ANORM * norm(inv(A)))`.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`, must match the factorization
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {Complex128Array} A - factored matrix from `zsytrf_rk` (column-major)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Complex128Array} e - super- or sub-diagonal entries of the block diagonal matrix `D`
* @param {integer} strideE - stride length for `e` (in complex elements)
* @param {NonNegativeInteger} offsetE - starting index for `e` (in complex elements)
* @param {Int32Array} IPIV - pivot indices from `zsytrf_rk` (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {number} anorm - the 1-norm of the original matrix `A`
* @param {Float64Array} rcond - output: `rcond[0]` is the reciprocal condition number
* @param {Complex128Array} WORK - workspace array of length at least `2*N`
* @param {integer} strideWork - stride length for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (in complex elements)
* @returns {integer} status code (0 = success)
*/
function zsycon3( uplo, N, A, strideA1, strideA2, offsetA, e, strideE, offsetE, IPIV, strideIPIV, offsetIPIV, anorm, rcond, WORK, strideWork, offsetWork ) {
	let ia, i;

	const sw = strideWork;
	const upper = ( uplo === 'upper' );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const Av = reinterpret( A, 0 );

	rcond[ 0 ] = 0.0;

	// Quick return if possible.
	if ( N === 0 ) {
		rcond[ 0 ] = 1.0;
		return 0;
	}
	if ( anorm <= 0.0 ) {
		return 0;
	}

	// Check that the diagonal matrix `D` is nonsingular. For complex symmetric, the diagonal can be fully complex; both real and imaginary parts must be zero.
	if ( upper ) {
		for ( i = N - 1; i >= 0; i -= 1 ) {
			if ( IPIV[ offsetIPIV + ( i * strideIPIV ) ] >= 0 ) {
				ia = ( offsetA * 2 ) + ( i * sa1 ) + ( i * sa2 );
				if ( Av[ ia ] === 0.0 && Av[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
		}
	} else {
		for ( i = 0; i < N; i += 1 ) {
			if ( IPIV[ offsetIPIV + ( i * strideIPIV ) ] >= 0 ) {
				ia = ( offsetA * 2 ) + ( i * sa1 ) + ( i * sa2 );
				if ( Av[ ia ] === 0.0 && Av[ ia + 1 ] === 0.0 ) {
					return 0;
				}
			}
		}
	}

	// Estimate the 1-norm of the inverse via Higham's `zlacn2` reverse-communication algorithm.
	const ISAVE = ISAVE_ZSYCON3;
	ISAVE.fill( 0 );
	const KASE = KASE_ZSYCON3;
	const EST = EST_ZSYCON3;
	EST[ 0 ] = 0.0;

	KASE[ 0 ] = 0;

	// `zlacn2` reverse-communication loop: `V = WORK[N..2N-1]` (scratch), `X = WORK[0..N-1]` (input/output vector).
	while ( true ) {
		zlacn2( N, WORK, sw, offsetWork + ( N * sw ), WORK, sw, offsetWork, EST, KASE, ISAVE, 1, 0 );

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		// Multiply by `inv(A)`: solve `A*X = WORK[0..N-1]` using `zsytrs_3`.
		zsytrs3( uplo, N, 1, A, strideA1, strideA2, offsetA, e, strideE, offsetE, IPIV, strideIPIV, offsetIPIV, WORK, sw, N * sw, offsetWork );
	}

	// Compute the estimate of the reciprocal condition number.
	const ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		rcond[ 0 ] = ( 1.0 / ainvnm ) / anorm;
	}

	return 0;
}


// EXPORTS //

export default zsycon3;
