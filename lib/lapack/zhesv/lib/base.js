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

import zhetrf from '../../zhetrf/lib/base.js';
import zhetrs from '../../zhetrs/lib/base.js';
import zhetrs2 from '../../zhetrs2/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `1` when `N = 0`, otherwise `N*NB`, with `NB` the ZHETRF block size.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	if ( N === 0 ) {
		return 1;
	}
	return N * ilaenv( 1, 'ZHETRF', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
}


// MAIN //

/**
* Computes the solution to a complex system of linear equations A·X = B
* where A is an N-by-N Hermitian matrix and X and B are N-by-NRHS matrices.
*
* The diagonal pivoting method is used to factor A as:
*   A = U · D · Uᴴ  (if uplo = 'U'), or
*   A = L · D · Lᴴ  (if uplo = 'L'),
*
* where U (or L) is a product of permutation and unit upper (lower)
* triangular matrices, and D is Hermitian and block diagonal with 1-by-1
* and 2-by-2 diagonal blocks.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @param {Complex128Array} A - input/output matrix A (N x N)
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Int32Array} IPIV - output pivot indices (0-based)
* @param {integer} strideIPIV - stride of IPIV
* @param {NonNegativeInteger} offsetIPIV - offset into IPIV
* @param {Complex128Array} B - input/output right hand side / solution
* @param {integer} strideB1 - first stride of B
* @param {integer} strideB2 - second stride of B
* @param {NonNegativeInteger} offsetB - offset into B
* @param {Complex128Array} WORK - workspace (length at least 1; for optimum performance `N*NB`, with `NB` the zhetrf block size from `ilaenv`)
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {integer} info - 0 if successful, >0 if D(i,i) is zero
*/
function zhesv( uplo, N, nrhs, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork ) {

	if ( N === 0 ) {
		return 0;
	}

	// Factor A
	const info = zhetrf( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork );

	if ( info === 0 ) {
		// Solve using the factorization. The caller owns WORK; when it provides
		// fewer than N elements we fall back to zhetrs (which needs none),
		// otherwise we use the faster zhetrs2 (which uses the workspace).
		if ( ( WORK.length - offsetWork ) < N ) {
			// Use zhetrs (no extra workspace needed)
			zhetrs( uplo, N, nrhs, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB );
		} else {
			// Use zhetrs2 (faster, uses workspace for zsyconv)
			zhetrs2( uplo, N, nrhs, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork );
		}
	}

	return info;
}


// EXPORTS //

export default zhesv;
export { computeOptimalWorkSize };
