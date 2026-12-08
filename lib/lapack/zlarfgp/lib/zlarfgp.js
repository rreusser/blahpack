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

import { stride2offset, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Generates an elementary reflector (Householder matrix) with non-negative β.
*
* @param {NonNegativeInteger} N - order of the reflector
* @param {Complex128Array} alpha - complex scalar, overwritten with beta
* @param {Complex128Array} x - complex vector, overwritten with `v`
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {Complex128Array} tau - output complex scalar
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {Complex128Array} `x`
*/
function zlarfgp( N, alpha, x, strideX, tau ) {
	const offsetAlpha = 0;
	const offsetTau = 0;
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	const ox = stride2offset( N - 1, strideX );
	return base( N, alpha, offsetAlpha, x, strideX, ox, tau, offsetTau );
}


// EXPORTS //

export default zlarfgp;
