/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
 * Finds the index of the element having the maximum sum of absolute values of.
 * real and imaginary parts in a double-precision complex vector.
 *
 *
 * @param {NonNegativeInteger} N - number of complex elements
 * @param {Complex128Array} zx - complex input vector
 * @param {integer} strideX - stride in complex elements
 * @param {NonNegativeInteger} offsetX - starting index (in complex elements)
 * @returns {integer} 0-based index of the max element, or -1 if N < 1
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Finds the index of the first element having maximum |Re(.)| + |Im(.)|, using alternative indexing semantics.
*
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - complex input vector
* @param {integer} strideX - stride in complex elements
* @param {NonNegativeInteger} offsetX - starting index (in complex elements)
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {integer} 0-based index of the max element, or -1 if N < 1
*/
function izamax( N, x, strideX, offsetX ) {
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, x, strideX, offsetX );
}


// EXPORTS //

export default izamax;
