/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MODULES //

const abs = Math.abs;


// MODULES //

import { maxnum, minnum } from '../../../util.js';


// MAIN //

/**
* Computes the reciprocal pivot growth factor `norm(A)/norm(U)` for a general banded matrix.
*
* The "max absolute element" norm is used. If this is much less than 1, the
* stability of the LU factorization of the (equilibrated) matrix A could be
* poor.
*
* @private
* @param {NonNegativeInteger} N - number of linear equations (order of the matrix)
* @param {NonNegativeInteger} kl - number of subdiagonals within the band of A
* @param {NonNegativeInteger} ku - number of superdiagonals within the band of A
* @param {NonNegativeInteger} ncols - number of columns to process
* @param {Float64Array} AB - original band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} AFB - LU factored band matrix from dgbtrf
* @param {integer} strideAFB1 - stride of the first dimension of `AFB`
* @param {integer} strideAFB2 - stride of the second dimension of `AFB`
* @param {NonNegativeInteger} offsetAFB - starting index for `AFB`
* @returns {number} reciprocal pivot growth factor
*/
function dla_gbrpvgrw( N, kl, ku, ncols, AB, strideAB1, strideAB2, offsetAB, AFB, strideAFB1, strideAFB2, offsetAFB ) {
	let rpvgrw, amax, umax, i, j;

	rpvgrw = 1.0;
	const kd = ku;

	for ( j = 0; j < ncols; j += 1 ) {
		amax = 0.0;
		umax = 0.0;

		// Scan original band matrix column j for max absolute element
		for ( i = Math.max( j - ku, 0 ); i < Math.min( j + kl + 1, N ); i += 1 ) {
			amax = maxnum( abs( AB[ offsetAB + (( kd + i - j ) * strideAB1) + (j * strideAB2) ] ), amax );
		}

		// Scan U factor column j for max absolute element
		for ( i = Math.max( j - ku, 0 ); i <= j; i += 1 ) {
			umax = maxnum( abs( AFB[ offsetAFB + (( kd + i - j ) * strideAFB1) + (j * strideAFB2) ] ), umax );
		}
		if ( umax !== 0.0 ) {
			rpvgrw = minnum( amax / umax, rpvgrw );
		}
	}
	return rpvgrw;
}


// EXPORTS //

export default dla_gbrpvgrw;
