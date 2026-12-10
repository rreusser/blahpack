// target: lib/lapack/dtgexc/lib/strided.js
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

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Reorders the generalized real Schur decomposition of a real matrix pair.
*
* @param {boolean} wantq - `true` : update the left transformation matrix Q; `false`: do not update Q.
* @param {boolean} wantz - `true` : update the right transformation matrix Z; `false`: do not update Z.
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} B - input matrix
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Float64Array} Q - input matrix
* @param {integer} strideQ1 - stride of the first dimension of `Q`
* @param {integer} strideQ2 - stride of the second dimension of `Q`
* @param {NonNegativeInteger} offsetQ - starting index for `Q`
* @param {Float64Array} Z - input matrix
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Int32Array} ifst - input/output (length-1 array): ifst, 0-based (the reference's is 1-based)
* @param {Int32Array} ilst - input/output (length-1 array): ilst (0-based)
* @param {Float64Array} WORK - workspace of length at least `1` when `N <= 1`, otherwise `4*N + 16`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} twentieth argument is invalid (rejected when `( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N`)
* @throws {RangeError} twenty-first argument is invalid (rejected when `( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N`)
* @returns {integer} status code (0 = success)
*/
function dtgexc( wantq, wantz, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, ifst, ilst, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let need;

	// Caller owns the workspace; assert it is a sufficiently large array so an
	// under-sized (or non-array) buffer is a loud RangeError, not a silent NaN
	// from an out-of-bounds read. DTGEXC checks LWORK >= 1 when N <= 1 (a quick
	// return that touches no workspace), otherwise LWORK >= 4*N + 16.
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N ) {
		throw new RangeError( format( 'invalid argument. Twentieth argument is invalid (rejected when `( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N`). Value: `%d`.', ifst[ 0 ] ) );
	}
	if ( ( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N ) {
		throw new RangeError( format( 'invalid argument. Twenty-first argument is invalid (rejected when `( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N`). Value: `%d`.', ilst[ 0 ] ) );
	}
	need = ( N <= 1 ) ? 1 : ( 4 * N ) + 16;
	if ( !WORK || ( WORK.length - offsetWork ) < need ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', need, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	return base( wantq, wantz, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, ifst, ilst, WORK, strideWork, offsetWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default dtgexc;
