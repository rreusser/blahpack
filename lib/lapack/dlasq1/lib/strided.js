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
 * Computes all the singular values of a real upper bidiagonal matrix of.
 * order N. The singular values are computed to high relative accuracy,
 * in the absence of denormalization, underflow, and overflow.
 *
 * The algorithm is the dqds procedure (differential quotient-difference
 * with shifts).
 *
 *
 * @param {NonNegativeInteger} N - number of rows and columns
 * @param {Float64Array} d - diagonal elements of the bidiagonal matrix, length N
 * @param {integer} strideD - stride length for `d`
 * @param {NonNegativeInteger} offsetD - starting index for `d`
 * @param {Float64Array} e - off-diagonal elements of the bidiagonal matrix in `e[0..N-2]`, length N (overwritten on exit)
 * @param {integer} strideE - stride length for `e`
 * @param {NonNegativeInteger} offsetE - starting index for `e`
 * @param {Float64Array} WORK - workspace array of length at least 4*N
 * @param {integer} strideWork - stride length for `WORK`
 * @param {NonNegativeInteger} offsetWork - starting index for `WORK`
 * @returns {integer} info - status code (0 = success)
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes the singular values of a real square bidiagonal matrix, using alternative indexing semantics.
*
* @param {NonNegativeInteger} N - number of rows and columns
* @param {Float64Array} d - diagonal elements of the bidiagonal matrix, length N
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - off-diagonal elements of the bidiagonal matrix in `e[0..N-2]`, length N (overwritten on exit)
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {Float64Array} WORK - workspace array of length at least 4*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {integer} info - status code (0 = success)
*/
function dlasq1( N, d, strideD, offsetD, e, strideE, offsetE, WORK, strideWork, offsetWork ) {
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( N === 0 ) {
		return 0;
	}
	const minWork = Math.max( 1, 4 * N );
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}

	return base( N, d, strideD, offsetD, e, strideE, offsetE, WORK, strideWork, offsetWork );
}


// EXPORTS //

export default dlasq1;
