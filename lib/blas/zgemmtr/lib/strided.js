/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { isMatrixTriangle, isTransposeOperation, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of the N-by-N matrix `C`, using alternative indexing semantics.
*
* @param {MatrixTriangle} uplo - specifies whether the upper (`'upper'`) or lower (`'lower'`) triangular part of `C` is updated; the other triangle is not referenced
* @param {TransposeOperation} transa - specifies `op(A)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {TransposeOperation} transb - specifies `op(B)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {NonNegativeInteger} N - order of the matrix `C` (rows of `op(A)`, columns of `op(B)`)
* @param {NonNegativeInteger} K - columns of `op(A)` and rows of `op(B)`
* @param {Complex128} alpha - complex scalar multiplying `op(A)·op(B)`
* @param {Complex128Array} A - complex input matrix (N-by-K when `transa` is `'no-transpose'`, else K-by-N)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Complex128Array} B - complex input matrix (K-by-N when `transb` is `'no-transpose'`, else N-by-K)
* @param {integer} strideB1 - stride of the first dimension of `B` (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (in complex elements)
* @param {Complex128} beta - complex scalar multiplying `C`; when zero, `C` need not be set on input
* @param {Complex128Array} C - complex input/output N-by-N matrix; only the `uplo` triangle is referenced and overwritten
* @param {integer} strideC1 - stride of the first dimension of `C` (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of `C` (in complex elements)
* @param {NonNegativeInteger} offsetC - starting index for `C` (in complex elements)
* @throws {TypeError} first argument must be a valid matrix triangle
* @throws {TypeError} second argument must be a valid transpose operation
* @throws {TypeError} third argument must be a valid transpose operation
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} fifth argument must be a nonnegative integer
* @returns {Complex128Array} `C`
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
* import zgemmtr from '@rreusser/blahpack/blas/zgemmtr';
*
* var A = new Complex128Array( [ 1, 1, 2, 0, 3, 0, 4, -1 ] );
* var B = new Complex128Array( [ 1, 0, 0, 1, 0, -1, 1, 0 ] );
* var C = new Complex128Array( 4 );
* var alpha = new Complex128( 1, 0 );
* var beta = new Complex128( 0, 0 );
*
* zgemmtr.strided( 'upper', 'no-transpose', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 );
*/
function zgemmtr( uplo, transa, transb, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	if ( !isMatrixTriangle( uplo ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid matrix triangle. Value: `%s`.', uplo ) );
	}
	if ( !isTransposeOperation( transa ) ) {
		throw new TypeError( format( 'invalid argument. Second argument must be a valid transpose operation. Value: `%s`.', transa ) );
	}
	if ( !isTransposeOperation( transb ) ) {
		throw new TypeError( format( 'invalid argument. Third argument must be a valid transpose operation. Value: `%s`.', transb ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( K < 0 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument must be a nonnegative integer. Value: `%d`.', K ) );
	}
	return base( uplo, transa, transb, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC );
}


// EXPORTS //

export default zgemmtr;
