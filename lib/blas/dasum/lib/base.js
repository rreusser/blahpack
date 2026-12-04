/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len */

// MAIN //

/**
* Computes the sum of absolute values of a double-precision floating-point vector.
*
* @private
* @param {NonNegativeInteger} N - number of indexed elements
* @param {Float64Array} x - input array
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @returns {number} sum of absolute values
*/
function dasum( N, x, strideX, offsetX ) {
	let dtemp, ix, m, i;

	dtemp = 0.0;
	if ( N <= 0 || strideX <= 0 ) {
		return dtemp;
	}
	ix = offsetX;

	// Use unrolled loops if stride is equal to 1...
	if ( strideX === 1 ) {
		m = N % 6;
		if ( m > 0 ) {
			for ( i = 0; i < m; i++ ) {
				dtemp += Math.abs( x[ ix ] );
				ix += 1;
			}
		}
		if ( N < 6 ) {
			return dtemp;
		}
		for ( i = m; i < N; i += 6 ) {
			// Left to right, as the reference evaluates DTEMP + DABS(DX(I)) + ... + DABS(DX(I+5)):
			dtemp = dtemp + Math.abs( x[ix] ) + Math.abs( x[ix+1] ) + Math.abs( x[ix+2] ) + Math.abs( x[ix+3] ) + Math.abs( x[ix+4] ) + Math.abs( x[ix+5] );
			ix += 6;
		}
		return dtemp;
	}
	for ( i = 0; i < N; i++ ) {
		dtemp += Math.abs( x[ ix ] );
		ix += strideX;
	}
	return dtemp;
}


// EXPORTS //

export default dasum;
