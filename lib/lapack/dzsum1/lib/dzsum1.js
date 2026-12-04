/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { stride2offset, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Forms the 1-norm of the complex vector using the true absolute value.
*
* @param {NonNegativeInteger} N - the number of elements in the vector CX.
* @param {Complex128Array} x - CX
* @param {integer} strideX - strideCX
* @returns {number} sum of absolute values
*/
function dzsum1( N, x, strideX ) {

	const ocx = stride2offset( N, strideX );
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, x, strideX, ocx );
}


// EXPORTS //

export default dzsum1;
