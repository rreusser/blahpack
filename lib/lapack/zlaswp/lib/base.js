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

import { reinterpret } from '../../../util.js';


// VARIABLES //

const BLOCK_SIZE = 32;


// MAIN //

/**
* Performs a series of row interchanges on a complex double-precision matrix `A` using pivot indices stored in `IPIV`.
*
* @private
* @param {NonNegativeInteger} N - number of columns in `A`
* @param {Complex128Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for `A` (in complex elements)
* @param {NonNegativeInteger} k1 - 0-based index of first row to interchange
* @param {NonNegativeInteger} k2 - 0-based index of last row to interchange
* @param {integer} inck - direction in which to apply pivots (-1 to apply pivots in reverse order; otherwise, apply in provided order)
* @param {Int32Array} IPIV - vector of pivot indices (0-based)
* @param {integer} strideIPIV - `IPIV` stride length
* @param {NonNegativeInteger} offsetIPIV - index offset for `IPIV`
* @returns {Complex128Array} permuted matrix `A`
*/
// Signature note: inck retained: INCX's sign selects pivot-application direction, distinct from strideIPIV
function zlaswp( N, A, strideA1, strideA2, offsetA, k1, k2, inck, IPIV, strideIPIV, offsetIPIV ) {
	let nrows, tmpR, tmpI, row, ia1, ia2, ip, i, j, k, n, o;

	// Compute the number of rows to be interchanged (callers pass inck = 1 with k1 <= k2, or -1 with k1 >= k2; an empty range gives nrows <= 0):
	nrows = ( ( k2 - k1 ) * inck ) + 1;

	// Reinterpret the complex matrix as interleaved real and imaginary parts, with strides and offset in Float64 elements:
	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;

	// Use loop tiling (BLOCK_SIZE-column blocks) for cache-efficient column-major access:
	const n32 = ( ( N / BLOCK_SIZE ) | 0 ) * BLOCK_SIZE;
	if ( n32 !== 0 ) {
		for ( j = 0; j < n32; j += BLOCK_SIZE ) {
			ip = offsetIPIV;
			for ( i = 0, k = k1; i < nrows; i++, k += inck ) {
				row = IPIV[ ip ];
				if ( row !== k ) {
					ia1 = oA + ( k * sa1 );
					ia2 = oA + ( row * sa1 );
					for ( n = j; n < j + BLOCK_SIZE; n++ ) {
						o = n * sa2;
						tmpR = Av[ ia1 + o ];
						tmpI = Av[ ia1 + o + 1 ];
						Av[ ia1 + o ] = Av[ ia2 + o ];
						Av[ ia1 + o + 1 ] = Av[ ia2 + o + 1 ];
						Av[ ia2 + o ] = tmpR;
						Av[ ia2 + o + 1 ] = tmpI;
					}
				}
				ip += strideIPIV;
			}
		}
	}
	if ( n32 !== N ) {
		ip = offsetIPIV;
		for ( i = 0, k = k1; i < nrows; i++, k += inck ) {
			row = IPIV[ ip ];
			if ( row !== k ) {
				ia1 = oA + ( k * sa1 );
				ia2 = oA + ( row * sa1 );
				for ( n = n32; n < N; n++ ) {
					o = n * sa2;
					tmpR = Av[ ia1 + o ];
					tmpI = Av[ ia1 + o + 1 ];
					Av[ ia1 + o ] = Av[ ia2 + o ];
					Av[ ia1 + o + 1 ] = Av[ ia2 + o + 1 ];
					Av[ ia2 + o ] = tmpR;
					Av[ ia2 + o + 1 ] = tmpI;
				}
			}
			ip += strideIPIV;
		}
	}
	return A;
}


// EXPORTS //

export default zlaswp;
