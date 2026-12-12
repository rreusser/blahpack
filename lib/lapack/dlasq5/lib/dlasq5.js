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

import { stride2offset } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes one dqds transform in ping-pong form with a shift.
*
* @param {integer} i0 - first index (0-based)
* @param {integer} n0 - last index (0-based)
* @param {Float64Array} z - input array
* @param {integer} strideZ - `z` stride length
* @param {integer} pp - ping-pong flag (0 or 1)
* @param {Float64Array} tau - input/output (length-1 array): shift value; set to zero when it is below `eps*(sigma+tau)/2`
* @param {number} sigma - accumulated shift
* @param {Float64Array} dmin - output (length-1 array): minimum value of d
* @param {Float64Array} dmin1 - output (length-1 array): minimum value of d, excluding D( N0 )
* @param {Float64Array} dmin2 - output (length-1 array): minimum value of d, excluding D( N0 ) and D( N0-1 )
* @param {Float64Array} dn - output (length-1 array): d(N0), the last value of d
* @param {Float64Array} dnm1 - output (length-1 array): d(N0-1)
* @param {Float64Array} dnm2 - output (length-1 array): d(N0-2)
* @param {boolean} ieee - flag for IEEE arithmetic
* @param {number} eps - machine epsilon
*/
function dlasq5( i0, n0, z, strideZ, pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee, eps ) {
	const oz = stride2offset( 4 * ( n0 + 1 ), strideZ );
	return base( i0, n0, z, strideZ, oz, pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee, eps );
}


// EXPORTS //

export default dlasq5;
