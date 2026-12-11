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
 * Reduce a general matrix to upper Hessenberg form (unblocked).
 *
 *
 * @param {NonNegativeInteger} N - number of columns
 * @param {integer} ilo - ilo
 * @param {integer} ihi - ihi
 * @param {Float64Array} A - input matrix
 * @param {integer} strideA1 - stride of the first dimension of `A`
 * @param {integer} strideA2 - stride of the second dimension of `A`
 * @param {NonNegativeInteger} offsetA - starting index for `A`
 * @param {Float64Array} TAU - input array
 * @param {integer} strideTAU - stride length for `TAU`
 * @param {NonNegativeInteger} offsetTAU - starting index for `TAU`
 * @param {Float64Array} WORK - output array
 * @param {integer} strideWork - stride length for `WORK`
 * @param {NonNegativeInteger} offsetWork - starting index for `WORK`
 * @returns {integer} status code (0 = success)
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Reduce a general matrix to upper Hessenberg form (unblocked).
*
* @param {NonNegativeInteger} N - number of columns
* @param {integer} ilo - it is assumed that A is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {integer} ihi - it is assumed that A is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {Float64Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} TAU - input array
* @param {integer} strideTAU - stride length for `TAU`
* @param {NonNegativeInteger} offsetTAU - starting index for `TAU`
* @param {Float64Array} WORK - output array
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @throws {RangeError} first argument must be a nonnegative integer
* @throws {RangeError} second argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`)
* @throws {RangeError} third argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`)
* @returns {integer} status code (0 = success)
*/
function dgehd2( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 || ( ilo + 1 ) > Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Second argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) < Math.min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N ) {
		throw new RangeError( format( 'invalid argument. Third argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`). Value: `%d`.', ihi ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( N === 0 ) {
		return 0;
	}
	const minWork = Math.max( 1, N );
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	return base( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork );
}


// EXPORTS //

export default dgehd2;
