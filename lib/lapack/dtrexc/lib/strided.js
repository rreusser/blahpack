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
* Reorders the real Schur factorization of a real matrix A = Q·T·Qᵀ, so that
* the diagonal block of T with row index IFST is moved to row ILST.
*
* The real Schur form T is reordered by an orthogonal similarity transformation
* Zᵀ · T · Z, and optionally the matrix Q of Schur vectors is updated by
* postmultiplication with Z.
*
* T must be in Schur canonical form (as output by DHSEQR), that is, block
* upper triangular with 1-by-1 and 2-by-2 diagonal blocks; each 2-by-2
* diagonal block has its diagonal elements equal and its off-diagonal elements
* of opposite sign.
*
* Note: IFST and ILST are 1-based (Fortran convention). They may be adjusted
* on return when they point to the second row of a 2-by-2 block.
*
* @param {('none'|'update')} compq - `'update'` to update Q, `'none'` to not update Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} T - the upper quasi-triangular matrix
* @param {integer} strideT1 - stride of the first dimension of T
* @param {integer} strideT2 - stride of the second dimension of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} Q - orthogonal matrix (updated if compq=`'update'`)
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Int32Array} ifst - input/output (length-1 array): row index of the block to move (0-based)
* @param {Int32Array} ilst - input/output (length-1 array): target row index (0-based)
* @param {Float64Array} WORK - workspace of length N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @throws {TypeError} first argument must be one of the following: "none", "update"
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} eleventh argument is invalid (rejected when `( ( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N ) && N > 0`)
* @throws {RangeError} twelfth argument is invalid (rejected when `( ( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N ) && N > 0`)
* @throws {TypeError} if a string argument is not a valid option
* @returns {integer} status code (0 = success)
*/
function dtrexc( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	if ( compq !== 'none' && compq !== 'update' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "none", "update". Value: `%s`.', compq ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N ) && N > 0 ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument is invalid (rejected when `( ( ifst[ 0 ] + 1 ) < 1 || ( ifst[ 0 ] + 1 ) > N ) && N > 0`). Value: `%d`.', ifst[ 0 ] ) );
	}
	if ( ( ( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N ) && N > 0 ) {
		throw new RangeError( format( 'invalid argument. Twelfth argument is invalid (rejected when `( ( ilst[ 0 ] + 1 ) < 1 || ( ilst[ 0 ] + 1 ) > N ) && N > 0`). Value: `%d`.', ilst[ 0 ] ) );
	}
	// Caller owns the workspace; assert it is a sufficiently large array so an
	// under-sized (or non-array) buffer is a loud RangeError, not a silent NaN
	// from an out-of-bounds read. WORK needs at least N elements (N === 0 is a
	// quick return that references no workspace).
	if ( N > 0 && ( !WORK || ( WORK.length - offsetWork ) < N ) ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', N, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	return base( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default dtrexc;
