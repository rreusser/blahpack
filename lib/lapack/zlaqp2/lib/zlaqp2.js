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

import { isLayout, stride2offset, format } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes a QR factorization with column pivoting of the M-by-N matrix A.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {NonNegativeInteger} M - total number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} offset - number of rows already factored
* @param {Complex128Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Int32Array} JPVT - column permutation, 0-based, updated in place: `JPVT[i] = k` means column `k` of the full matrix `A` is in position `i` of `A*P`; columns swapped here have their entries swapped
* @param {integer} strideJPVT - `JPVT` stride length
* @param {Complex128Array} TAU - input array
* @param {integer} strideTAU - `TAU` stride length
* @param {Float64Array} VN1 - input array
* @param {integer} strideVN1 - `VN1` stride length
* @param {Float64Array} VN2 - input array
* @param {integer} strideVN2 - `VN2` stride length
* @param {(Complex128Array|null)} WORK - input array
* @throws {TypeError} first argument must be a valid order
* @returns {Float64Array} `VN2`
*/
function zlaqp2( order, M, N, offset, A, LDA, JPVT, strideJPVT, TAU, strideTAU, VN1, strideVN1, VN2, strideVN2, WORK ) {
	let sa1, sa2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( M < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', M ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( order === 'row-major' && LDA < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Sixth argument must be greater than or equal to max(1,N). Value: `%d`.', LDA ) );
	}
	if ( order === 'column-major' && LDA < Math.max( 1, M ) ) {
		throw new RangeError( format( 'invalid argument. Sixth argument must be greater than or equal to max(1,M). Value: `%d`.', LDA ) );
	}
	if ( order === 'column-major' ) {
		sa1 = 1;
		sa2 = LDA;
	} else {
		sa1 = LDA;
		sa2 = 1;
	}
	const oj = stride2offset( N, strideJPVT );
	const ot = stride2offset( Math.min( M, N ), strideTAU );
	const ovn1 = stride2offset( N, strideVN1 );
	const ovn2 = stride2offset( N, strideVN2 );
	( { WORK } = workspace( N, WORK ) );
	return strided( M, N, offset, A, sa1, sa2, 0, JPVT, strideJPVT, oj, TAU, strideTAU, ot, VN1, strideVN1, ovn1, VN2, strideVN2, ovn2, WORK, 1, 0 );
}


// EXPORTS //

export default zlaqp2;
