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
 * Returns sqrt(x² + y²), taking care not to cause unnecessary.
 * overflow and unnecessary underflow.
 *
 *
 * @param {number} x - first value
 * @param {number} y - second value
 * @returns {number} sqrt(x² + y²)
 */

// MODULES //

import base from './base.js';


// MAIN //

/**
* Returns sqrt(x² + y²), taking care not to cause unnecessary overflow and unnecessary underflow, using alternative indexing semantics.
*
* @param {number} x - first value
* @param {number} y - second value
* @returns {number} sqrt(x² + y²)
*/
function dlapy2( x, y ) {
	return base( x, y );
}


// EXPORTS //

export default dlapy2;
