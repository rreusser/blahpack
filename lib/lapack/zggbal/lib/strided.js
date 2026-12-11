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
 * CABS1: sum of absolute values of real and imaginary parts.
 *
 *
 * @param {Float64Array} arr - interleaved complex array
 * @param {integer} idx - index of real part
 * @returns {number} |re| + |im|
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Balances a pair of general complex matrices (A, B).
*
* @param {('none'|'permute'|'scale'|'both')} job - `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Complex128Array} A - first complex matrix (modified in-place)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} B - second complex matrix (modified in-place)
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (complex elements)
* @param {Int32Array} ilo - output (length-1 array): `ilo` (0-based)
* @param {Int32Array} ihi - output (length-1 array): iLO and IHI are set to integers such that on exit A(i,j) = 0 and B(i,j) = 0 if i > j and j = 0,...,ilo-1 or i = ihi+1,...,N-1 (0-based)
* @param {Float64Array} LSCALE - left scaling/permutation factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideLSCALE - stride for LSCALE
* @param {NonNegativeInteger} offsetLSCALE - starting index for LSCALE
* @param {Float64Array} RSCALE - right scaling/permutation factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideRSCALE - stride for RSCALE
* @param {NonNegativeInteger} offsetRSCALE - starting index for RSCALE
* @param {Float64Array} WORK - workspace array (length >= 6*N)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @throws {TypeError} first argument must be one of the following: "both", "none", "permute", "scale"
* @throws {RangeError} second argument must be a nonnegative integer
* @returns {integer} status code (0 = success)
*/
function zggbal( job, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, WORK, strideWork, offsetWork ) {
	if ( job !== 'both' && job !== 'none' && job !== 'permute' && job !== 'scale' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "both", "none", "permute", "scale". Value: `%s`.', job ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	const minWork = Math.max( 1, 6 * N );
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}

	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	return base( job, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, WORK, strideWork, offsetWork );
}


// EXPORTS //

export default zggbal;
