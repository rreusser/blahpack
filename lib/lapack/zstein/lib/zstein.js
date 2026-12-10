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

import { isLayout, stride2offset, format } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes the eigenvectors of a real symmetric tridiagonal matrix T corresponding to specified eigenvalues, using inverse iteration.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {NonNegativeInteger} N - the order of the matrix.
* @param {Float64Array} d - the n diagonal elements of the tridiagonal matrix T.
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} e - the (n-1) subdiagonal elements of the tridiagonal matrix T, stored in elements 1 to N-1.
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} M - the number of eigenvectors to be found. 0 <= M <= N.
* @param {Float64Array} w - the first M elements of W contain the eigenvalues for which eigenvectors are to be computed.
* @param {integer} strideW - stride length for `w`
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue, as returned by `dstebz` (the reference's values are 1-based); nondecreasing; a negative value `~b` (an eigenvalue of block `b` that `dstebz` did not converge) matches no block
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {Int32Array} ISPLIT - 0-based index of the last row of each block, as returned by `dstebz` (the reference's values are 1-based)
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {Complex128Array} Z - the computed eigenvectors.
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `5 * N` elements
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `N` elements
* @param {Int32Array} IFAIL - output: the first `info` entries are the 0-based indices of the eigenvectors that failed to converge; every other entry of the first M is -1, where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride length for `IFAIL`
* @throws {TypeError} first argument must be a valid order
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} seventh argument is invalid (rejected when `M < 0 || M > N`)
* @throws {RangeError} fifteenth argument must be greater than or equal to `max( 1, N )` (column-major)
* @throws {RangeError} fifteenth argument must be greater than or equal to `max( 1, M )` (row-major)
* @returns {integer} info status code
*/
function zstein( order, N, d, strideD, e, strideE, M, w, strideW, IBLOCK, strideIBLOCK, ISPLIT, strideISPLIT, Z, LDZ, WORK, IWORK, IFAIL, strideIFAIL ) { // eslint-disable-line max-len, max-params

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( M < 0 || M > N ) {
		throw new RangeError( format( 'invalid argument. Seventh argument is invalid (rejected when `M < 0 || M > N`). Value: `%d`.', M ) );
	}
	if ( order === 'column-major' && ( LDZ < Math.max( 1, N ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifteenth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDZ ) );
	}
	if ( order === 'row-major' && ( LDZ < Math.max( 1, M ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifteenth argument must be greater than or equal to max(1,%d). Value: `%d`.', M, LDZ ) );
	}
	const sz1 = ( order === 'column-major' ) ? 1 : LDZ;
	const sz2 = ( order === 'column-major' ) ? LDZ : 1;
	const od = stride2offset( N, strideD );
	const oe = stride2offset( N - 1, strideE );
	const ow = stride2offset( N, strideW );
	const oiblock = stride2offset( N, strideIBLOCK );
	const oisplit = stride2offset( N, strideISPLIT );
	( { WORK, IWORK } = workspace( N, WORK, IWORK ) );
	const oifail = stride2offset( M, strideIFAIL );
	return strided( N, d, strideD, od, e, strideE, oe, M, w, strideW, ow, IBLOCK, strideIBLOCK, oiblock, ISPLIT, strideISPLIT, oisplit, Z, sz1, sz2, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, strideIFAIL, oifail ); // eslint-disable-line max-len
}


// EXPORTS //

export default zstein;
