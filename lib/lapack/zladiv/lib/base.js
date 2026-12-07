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

import { reinterpret } from '../../../util.js';
import dladiv from '../../dladiv/lib/base.js';


// VARIABLES //

// dladiv's outputs; one pair per module, so a division allocates nothing.
const P = new Float64Array( 1 );
const Q = new Float64Array( 1 );


// MAIN //

/**
* Performs complex division: out = X / Y, where X and Y are complex.
*
* The computation will not overflow on an intermediary step unless
* the result overflows.
*
* @private
* @param {Complex128Array} x - numerator complex number
* @param {NonNegativeInteger} offsetX - offset (in complex elements) into x
* @param {Complex128Array} y - denominator complex number
* @param {NonNegativeInteger} offsetY - offset (in complex elements) into y
* @param {Complex128Array} out - output complex number
* @param {NonNegativeInteger} offsetOut - offset (in complex elements) into out
* @returns {Complex128Array} out
*/
// Signature note: complex FUNCTION result returned via an (out, offset) pair; X/Y complex inputs are (arr, offset) pairs
function zladiv( x, offsetX, y, offsetY, out, offsetOut ) {
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	const ov = reinterpret( out, 0 );
	const ox = offsetX * 2;
	const oy = offsetY * 2;
	const oo = offsetOut * 2;
	dladiv( xv[ ox ], xv[ ox + 1 ], yv[ oy ], yv[ oy + 1 ], P, Q );
	ov[ oo ] = P[ 0 ];
	ov[ oo + 1 ] = Q[ 0 ];
	return out;
}


// EXPORTS //

export default zladiv;
