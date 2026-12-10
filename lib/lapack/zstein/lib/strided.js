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
* Computes the eigenvectors of a real symmetric tridiagonal matrix T
* corresponding to specified eigenvalues, using inverse iteration.
* The output is stored in a complex array (imaginary parts are zero).
*
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - diagonal elements of T, length N
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - offset for d
* @param {Float64Array} e - subdiagonal elements of T, length N-1
* @param {integer} strideE - stride for e
* @param {NonNegativeInteger} offsetE - offset for e
* @param {NonNegativeInteger} M - number of eigenvectors to compute
* @param {Float64Array} w - eigenvalues (first M elements), grouped by block
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - offset for w
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue, as returned by `dstebz` (the reference's values are 1-based); nondecreasing; a negative value `~b` (an eigenvalue of block `b` that `dstebz` did not converge) matches no block
* @param {integer} strideIBLOCK - stride for IBLOCK
* @param {NonNegativeInteger} offsetIBLOCK - offset for IBLOCK
* @param {Int32Array} ISPLIT - 0-based index of the last row of each block, as returned by `dstebz` (the reference's values are 1-based)
* @param {integer} strideISPLIT - stride for ISPLIT
* @param {NonNegativeInteger} offsetISPLIT - offset for ISPLIT
* @param {Complex128Array} Z - output eigenvectors (N x M column-major), strides in complex elements
* @param {integer} strideZ1 - first dimension stride for Z (complex elements)
* @param {integer} strideZ2 - second dimension stride for Z (complex elements)
* @param {NonNegativeInteger} offsetZ - offset for Z (complex elements)
* @param {Float64Array} WORK - workspace of length 5*N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - offset for WORK
* @param {Int32Array} IWORK - integer workspace of length N
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - offset for IWORK
* @param {Int32Array} IFAIL - output: the first `info` entries are the 0-based indices of the eigenvectors that failed to converge; every other entry of the first M is -1, where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - offset for IFAIL
* @throws {RangeError} first argument must be a nonnegative integer
* @throws {RangeError} eighth argument is invalid (rejected when `M < 0 || M > N`)
* @returns {integer} info: 0 = success, >0 = number of non-converged eigenvectors
*/
function zstein( N, d, strideD, offsetD, e, strideE, offsetE, M, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) { // eslint-disable-line max-len, max-params
	let need;
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( M < 0 || M > N ) {
		throw new RangeError( format( 'invalid argument. Eighth argument is invalid (rejected when `M < 0 || M > N`). Value: `%d`.', M ) );
	}
	// Caller owns the workspaces; assert they are sufficiently large arrays so an
	// under-sized (or non-array) buffer is a loud RangeError, not a silent NaN.
	// WORK (5*N) and IWORK (N) are only touched when N > 0 && M > 0 (otherwise a
	// quick return).
	if ( N > 0 && M > 0 ) {
		need = 5 * N;
		if ( !WORK || ( WORK.length - offsetWork ) < need ) {
			throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', need, offsetWork, ( WORK ) ? WORK.length : 0 ) ); // eslint-disable-line max-len
		}
		if ( !IWORK || ( IWORK.length - offsetIWork ) < N ) {
			throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', N, offsetIWork, ( IWORK ) ? IWORK.length : 0 ) ); // eslint-disable-line max-len
		}
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( strideIWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideIWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideIWork ) );
	}
	return base( N, d, strideD, offsetD, e, strideE, offsetE, M, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ); // eslint-disable-line max-len
}


// EXPORTS //

export default zstein;
