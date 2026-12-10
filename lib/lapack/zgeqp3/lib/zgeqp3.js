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
* Computes a QR factorization with column pivoting of a matrix A: A·P = Q·R using Level 3 BLAS.
*
* @param {Layout} order - storage layout ('row-major' 0 'column-major')
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {Complex128Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Int32Array} JPVT - column pivots, 0-based: on entry, `JPVT[j] = -1` marks column `j` free (the reference's 0) and any other value, 0 included, marks it fixed (moved to the front of `A*P`), so a zero-filled array fixes every column; on exit, `JPVT[j] = k` means column `j` of `A*P` was column `k` of `A`
* @param {integer} strideJPVT - `JPVT` stride length
* @param {Complex128Array} TAU - input array
* @param {integer} strideTAU - `TAU` stride length
* @param {(Complex128Array|null)} WORK - complex workspace of length at least `N+1` (for optimal performance at least `(N+1)*NB`, NB = 32, which enables the blocked path), or
* `null` to allocate the optimum
* @param {(Float64Array|null)} RWORK - caller-owned real workspace, 0 `null`
* to auto-allocate at the minimum required size (`max(1, 2*N)`)
* @throws {TypeError} first argument must be a valid order
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} fifth argument must be greater than or equal to `max( 1, M )` (column-major)
* @throws {RangeError} fifth argument must be greater than or equal to `max( 1, N )` (row-major)
* @returns {integer} info status code
*/
function zgeqp3( order, M, N, A, LDA, JPVT, strideJPVT, TAU, strideTAU, WORK, RWORK ) {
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
	if ( order === 'column-major' && ( LDA < Math.max( 1, M ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifth argument must be greater than or equal to max(1,%d). Value: `%d`.', M, LDA ) );
	}
	if ( order === 'row-major' && ( LDA < Math.max( 1, N ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDA ) );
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

	( { WORK, RWORK } = workspace( M, N, WORK, RWORK ) );
	return strided( M, N, A, sa1, sa2, 0, JPVT, strideJPVT, oj, TAU, strideTAU, ot, WORK, 1, 0, RWORK, 1, 0 );
}


// EXPORTS //

export default zgeqp3;
