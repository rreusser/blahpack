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
 * Generate a complex elementary reflector H of order N, such that.
 *
 *   Hᴴ·( alpha ) = ( beta ),   Hᴴ·H = I,
 *      (   x   )   (   0  )
 *
 * where alpha and beta are scalars, with beta real, and x is an
 * (N-1)-element complex vector.
 *
 * H is represented in the form
 *
 *   H = I - tau·( 1 )·( 1  vᴴ )
 *               ( v )
 *
 *
 * @param {NonNegativeInteger} N - order of the reflector
 * @param {Complex128Array} alpha - complex scalar, overwritten with beta
 * @param {NonNegativeInteger} offsetAlpha - starting index for alpha (in complex elements)
 * @param {Complex128Array} x - complex vector, overwritten with v
 * @param {integer} strideX - stride for x (in complex elements)
 * @param {NonNegativeInteger} offsetX - starting index for x (in complex elements)
 * @param {Complex128Array} tau - output complex scalar
 * @param {NonNegativeInteger} offsetTau - starting index for tau (in complex elements)
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Generates an elementary reflector (Householder matrix), using alternative indexing semantics.
*
* @param {NonNegativeInteger} N - order of the reflector
* @param {Complex128Array} alpha - complex scalar, overwritten with beta
* @param {NonNegativeInteger} offsetAlpha - starting index for alpha (in complex elements)
* @param {Complex128Array} x - complex vector, overwritten with v
* @param {integer} strideX - stride for x (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (in complex elements)
* @param {Complex128Array} tau - output complex scalar
* @param {NonNegativeInteger} offsetTau - starting index for tau (in complex elements)
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {Complex128Array} `x`
*/
function zlarfg( N, alpha, offsetAlpha, x, strideX, offsetX, tau, offsetTau ) {
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, alpha, offsetAlpha, x, strideX, offsetX, tau, offsetTau );
}


// EXPORTS //

export default zlarfg;
