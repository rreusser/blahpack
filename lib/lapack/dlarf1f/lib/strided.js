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
 * Applies a real elementary reflector H, with an implicit unit first element of v, to a real M-by-N matrix C.
 * from either the left or the right.
 *
 * `H = I - tau*v*v**T`
 *
 *
 * @param {OperationSide} side - `'left'` or `'right'`
 * @param {NonNegativeInteger} M - number of rows of C
 * @param {NonNegativeInteger} N - number of columns of C
 * @param {Float64Array} v - reflector vector
 * @param {integer} strideV - stride for v
 * @param {NonNegativeInteger} offsetV - starting index for v
 * @param {number} tau - scalar factor
 * @param {Float64Array} C - matrix, modified in-place
 * @param {integer} strideC1 - stride of first dimension of C
 * @param {integer} strideC2 - stride of second dimension of C
 * @param {NonNegativeInteger} offsetC - starting index for C
 * @param {Float64Array} WORK - workspace array
 * @param {integer} strideWork - stride for WORK
 * @param {NonNegativeInteger} offsetWork - starting index for WORK
 * @throws {TypeError} First argument must be a valid operation side
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { isOperationSide, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Applies a real elementary reflector H, with an implicit unit first element of v, to a real M-by-N matrix C.
*
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Float64Array} v - reflector vector
* @param {integer} strideV - stride for v
* @param {NonNegativeInteger} offsetV - starting index for v
* @param {number} tau - scalar factor
* @param {Float64Array} C - matrix, modified in-place
* @param {integer} strideC1 - stride of first dimension of C
* @param {integer} strideC2 - stride of second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Float64Array} WORK - workspace array
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @throws {TypeError} first argument must be a valid operation side
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} third argument must be a nonnegative integer
* @returns {Float64Array} `C`
*
* @example
* import dlarf1f from '@rreusser/blahpack/lapack/dlarf1f';
*
* var C = new Float64Array( [ 1.0, 2.0 ] );
* var v = new Float64Array( [ 0.0, 1.0 ] );
* var WORK = new Float64Array( 1 );
*
* dlarf1f.strided( 'left', 2, 1, v, 1, 0, 1.0, C, 1, 2, 0, WORK, 1, 0 );
* // C => <Float64Array>[ -2.0, -1.0 ]
*/
function dlarf1f( side, M, N, v, strideV, offsetV, tau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	if ( !isOperationSide( side ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid operation side. Value: `%s`.', side ) );
	}
	if ( M < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', M ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( M === 0 || N === 0 ) {
		return C;
	}
	const minWork = ( side === 'left' ) ? Math.max( 1, N ) : Math.max( 1, M );
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}

	return base( side, M, N, v, strideV, offsetV, tau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork );
}


// EXPORTS //

export default dlarf1f;
