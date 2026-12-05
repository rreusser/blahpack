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

import { isLayout, isMatrixTriangle, isTransposeOperation, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of the N-by-N matrix `C`.
*
* @param {Layout} order - storage layout (`'row-major'` or `'column-major'`)
* @param {MatrixTriangle} uplo - specifies whether the upper (`'upper'`) or lower (`'lower'`) triangular part of `C` is updated; the other triangle is not referenced
* @param {TransposeOperation} transa - specifies `op(A)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {TransposeOperation} transb - specifies `op(B)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {NonNegativeInteger} N - order of the matrix `C` (rows of `op(A)`, columns of `op(B)`)
* @param {NonNegativeInteger} K - columns of `op(A)` and rows of `op(B)`
* @param {Complex128} alpha - complex scalar multiplying `op(A)·op(B)`
* @param {Complex128Array} A - complex input matrix (N-by-K when `transa` is `'no-transpose'`, else K-by-N)
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Complex128Array} B - complex input matrix (K-by-N when `transb` is `'no-transpose'`, else N-by-K)
* @param {PositiveInteger} LDB - leading dimension of `B`
* @param {Complex128} beta - complex scalar multiplying `C`; when zero, `C` need not be set on input
* @param {Complex128Array} C - complex input/output N-by-N matrix; only the `uplo` triangle is referenced and overwritten
* @param {PositiveInteger} LDC - leading dimension of `C`
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be a valid matrix triangle
* @throws {TypeError} third argument must be a valid transpose operation
* @throws {TypeError} fourth argument must be a valid transpose operation
* @throws {RangeError} fifth argument must be a nonnegative integer
* @throws {RangeError} sixth argument must be a nonnegative integer
* @throws {RangeError} ninth argument must be greater than or equal to `max( 1, transa === 'no-transpose' ? N : K )` (column-major)
* @throws {RangeError} ninth argument must be greater than or equal to `max( 1, transa === 'no-transpose' ? K : N )` (row-major)
* @throws {RangeError} eleventh argument must be greater than or equal to `max( 1, transb === 'no-transpose' ? K : N )` (column-major)
* @throws {RangeError} eleventh argument must be greater than or equal to `max( 1, transb === 'no-transpose' ? N : K )` (row-major)
* @throws {RangeError} fourteenth argument must be greater than or equal to `max( 1, N )`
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
* zgemmtr( 'column-major', 'lower', 'no-transpose', 'no-transpose', 2, 2, alpha, A, 2, B, 2, beta, C, 2 );
*/
function zgemmtr( order, uplo, transa, transb, N, K, alpha, A, LDA, B, LDB, beta, C, LDC ) {
	let sa1, sa2, sb1, sb2, sc1, sc2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( !isMatrixTriangle( uplo ) ) {
		throw new TypeError( format( 'invalid argument. Second argument must be a valid matrix triangle. Value: `%s`.', uplo ) );
	}
	if ( !isTransposeOperation( transa ) ) {
		throw new TypeError( format( 'invalid argument. Third argument must be a valid transpose operation. Value: `%s`.', transa ) );
	}
	if ( !isTransposeOperation( transb ) ) {
		throw new TypeError( format( 'invalid argument. Fourth argument must be a valid transpose operation. Value: `%s`.', transb ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( K < 0 ) {
		throw new RangeError( format( 'invalid argument. Sixth argument must be a nonnegative integer. Value: `%d`.', K ) );
	}
	if ( order === 'column-major' && ( LDA < Math.max( 1, transa === 'no-transpose' ? N : K ) ) ) {
		throw new RangeError( format( 'invalid argument. Ninth argument must be greater than or equal to max(1,%d). Value: `%d`.', transa === 'no-transpose' ? N : K, LDA ) );
	}
	if ( order === 'row-major' && ( LDA < Math.max( 1, transa === 'no-transpose' ? K : N ) ) ) {
		throw new RangeError( format( 'invalid argument. Ninth argument must be greater than or equal to max(1,%d). Value: `%d`.', transa === 'no-transpose' ? K : N, LDA ) );
	}
	if ( order === 'column-major' && ( LDB < Math.max( 1, transb === 'no-transpose' ? K : N ) ) ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument must be greater than or equal to max(1,%d). Value: `%d`.', transb === 'no-transpose' ? K : N, LDB ) );
	}
	if ( order === 'row-major' && ( LDB < Math.max( 1, transb === 'no-transpose' ? N : K ) ) ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument must be greater than or equal to max(1,%d). Value: `%d`.', transb === 'no-transpose' ? N : K, LDB ) );
	}
	if ( LDC < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Fourteenth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDC ) );
	}
	if ( order === 'column-major' ) {
		sa1 = 1;
		sa2 = LDA;
		sb1 = 1;
		sb2 = LDB;
		sc1 = 1;
		sc2 = LDC;
	} else {
		sa1 = LDA;
		sa2 = 1;
		sb1 = LDB;
		sb2 = 1;
		sc1 = LDC;
		sc2 = 1;
	}
	return base( uplo, transa, transb, N, K, alpha, A, sa1, sa2, 0, B, sb1, sb2, 0, beta, C, sc1, sc2, 0 );
}


// EXPORTS //

export default zgemmtr;
