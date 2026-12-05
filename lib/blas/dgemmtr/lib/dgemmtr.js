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

import { isLayout, format, isMatrixTriangle, isTransposeOperation } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Performs the matrix-matrix operation C := α·op(A)·op(B) + β·C, updating only the upper or lower triangle of `C`.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {MatrixTriangle} uplo - specifies whether the upper (`'upper'`) or lower (`'lower'`) triangle of `C` is updated
* @param {TransposeOperation} transa - specifies op(A): `'no-transpose'` or `'transpose'`
* @param {TransposeOperation} transb - specifies op(B): `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} N - order of `C`, number of rows of op(A), and number of columns of op(B)
* @param {NonNegativeInteger} K - number of columns of op(A) and number of rows of op(B)
* @param {number} alpha - scalar multiplier for op(A)·op(B)
* @param {Float64Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Float64Array} B - input matrix
* @param {PositiveInteger} LDB - leading dimension of `B`
* @param {number} beta - scalar multiplier for `C`
* @param {Float64Array} C - input/output matrix (only the `uplo` triangle is accessed)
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
* @returns {Float64Array} `C`
*
* @example
* import dgemmtr from '@rreusser/blahpack/blas/dgemmtr';
*
* var A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
* var B = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
* var C = new Float64Array( [ 0.0, 99.0, 0.0, 0.0 ] );
*
* dgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 2, 2, 1.0, A, 2, B, 2, 0.0, C, 2 );
* // C => <Float64Array>[ 23.0, 99.0, 31.0, 46.0 ]
*/
function dgemmtr( order, uplo, transa, transb, N, K, alpha, A, LDA, B, LDB, beta, C, LDC ) {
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

export default dgemmtr;
