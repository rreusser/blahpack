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

import zlacgv from '../../zlacgv/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
import zlarf1f from '../../zlarf1f/lib/base.js';


// MAIN //

/**
* Computes an LQ factorization of a complex M-by-N matrix A = L * Q.
* using Householder reflections (unblocked algorithm).
*
* @private
* @param {NonNegativeInteger} M - number of rows in A
* @param {NonNegativeInteger} N - number of columns in A
* @param {Complex128Array} A - input/output matrix (column-major)
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} TAU - output array of scalar factors
* @param {integer} strideTAU - stride for TAU (in complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (in complex elements)
* @param {Complex128Array} WORK - workspace array (length >= M)
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @returns {integer} info - 0 if successful
*/
function zgelq2( M, N, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let tau_off, i;

	/* @complex-arrays A, TAU, WORK */

	const K = Math.min( M, N );

	for ( i = 0; i < K; i++ ) {
		// Complex-element offset of A(i,i)

		// Caii = offsetA + i * strideA1 + i * strideA2

		// Conjugate the i-th row from column i to N-1

		// Zlacgv accepts Complex128Array with complex-element stride/offset
		zlacgv( N - i, A, strideA2, offsetA + (i * strideA1) + (i * strideA2) );

		// tau(i) complex-element offset
		tau_off = offsetTAU + (i * strideTAU);

		// Generate elementary reflector H(i) to annihilate A(i, i+1:N-1)

		// Zlarfg accepts Complex128Array with complex-element strides/offsets
		zlarfg( N - i, A, offsetA + (i * strideA1) + (i * strideA2), A, strideA2, offsetA + (i * strideA1) + (Math.min( i + 1, N - 1 ) * strideA2), TAU, tau_off );

		if ( i < M - 1 ) {
			// Apply H(i) to A(i+1:M-1, i:N-1) from the right (v(1) = 1 is implicit)

			// Zlarf1f accepts Complex128Array with complex-element strides/offsets
			zlarf1f( 'right', M - i - 1, N - i, A, strideA2, offsetA + (i * strideA1) + (i * strideA2), TAU, tau_off, A, strideA1, strideA2, offsetA + (( i + 1 ) * strideA1) + (i * strideA2), WORK, strideWork, offsetWork );
		}

		// Unconjugate the i-th row from column i to N-1
		zlacgv( N - i, A, strideA2, offsetA + (i * strideA1) + (i * strideA2) );
	}
	return 0;
}


// EXPORTS //

export default zgelq2;
