/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
 * Computes the value of the one-norm, Frobenius norm, infinity-norm, or the.
 * largest absolute value of any element of a real symmetric matrix.
 *
 * For a symmetric matrix, the one-norm equals the infinity-norm.
 *
 *
 * @param {string} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
 * @param {string} uplo - `'upper'` or `'lower'`
 * @param {NonNegativeInteger} N - order of the matrix
 * @param {Float64Array} A - real symmetric matrix
 * @param {integer} strideA1 - first dimension stride for A
 * @param {integer} strideA2 - second dimension stride for A
 * @param {NonNegativeInteger} offsetA - starting index for A
 * @param {Float64Array} WORK - workspace array (length >= N for `'one-norm'`/`'inf-norm'` norms)
 * @param {integer} strideWork - stride for WORK
 * @param {NonNegativeInteger} offsetWork - starting index for WORK
 * @throws {TypeError} Second argument must be a valid matrix triangle
 * @returns {number} norm value
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { isMatrixTriangle, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Returns the value of the 1-norm, or the Frobenius norm, or the infinity norm, or the element of largest absolute value of a real symmetric matrix, using alternative indexing semantics.
*
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - real symmetric matrix
* @param {integer} strideA1 - first dimension stride for A
* @param {integer} strideA2 - second dimension stride for A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} WORK - workspace array (length >= N for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @throws {TypeError} first argument must be one of the following: "one-norm", "max", "inf-norm", "frobenius"
* @throws {TypeError} second argument must be a valid matrix triangle
* @throws {RangeError} third argument must be a nonnegative integer
* @returns {number} norm value
*/
function dlansy( norm, uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) {
	if ( norm !== 'one-norm' && norm !== 'max' && norm !== 'inf-norm' && norm !== 'frobenius' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "one-norm", "max", "inf-norm", "frobenius". Value: `%s`.', norm ) );
	}
	if ( !isMatrixTriangle( uplo ) ) {
		throw new TypeError( format( 'invalid argument. Second argument must be a valid matrix triangle. Value: `%s`.', uplo ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( N === 0 ) {
		return 0.0;
	}
	const minWork = ( norm === 'one-norm' || norm === 'inf-norm' ) ? Math.max( 1, N ) : 1;
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	return base( norm, uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
}


// EXPORTS //

export default dlansy;
