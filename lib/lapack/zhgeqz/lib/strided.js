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
 * Compute the eigenvalues of a complex matrix pair (H, T), where H is.
 * upper Hessenberg and T is upper triangular, using the single-shift QZ
 * method. Optionally compute the Schur form and/or Schur vectors.
 *
 * Complex elements are stored as interleaved real/imaginary pairs.
 * Element (i, j) has real part at `offset + i*stride1 + j*stride2` and
 * imaginary part at `offset + i*stride1 + j*stride2 + 1`.
 *
 *
 * @param {string} job - `'eigenvalues'` or `'schur'`
 * @param {string} compq - `'none'`, `'initialize'`, or `'update'`
 * @param {string} compz - `'none'`, `'initialize'`, or `'update'`
 * @param {NonNegativeInteger} N - order of matrices H, T, Q, Z
 * @param {integer} ilo - start of active block (1-based)
 * @param {integer} ihi - end of active block (1-based)
 * @param {Complex128Array} H - upper Hessenberg matrix
 * @param {integer} strideH1 - row stride for H (complex elements)
 * @param {integer} strideH2 - column stride for H (complex elements)
 * @param {NonNegativeInteger} offsetH - starting index for H (complex elements)
 * @param {Complex128Array} T - upper triangular matrix
 * @param {integer} strideT1 - row stride for T (complex elements)
 * @param {integer} strideT2 - column stride for T (complex elements)
 * @param {NonNegativeInteger} offsetT - starting index for T (complex elements)
 * @param {Complex128Array} ALPHA - output eigenvalue numerators
 * @param {integer} strideALPHA - stride for ALPHA (complex elements)
 * @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA (complex elements)
 * @param {Complex128Array} BETA - output eigenvalue denominators
 * @param {integer} strideBETA - stride for BETA (complex elements)
 * @param {NonNegativeInteger} offsetBETA - starting index for BETA (complex elements)
 * @param {Complex128Array} Q - left Schur vectors
 * @param {integer} strideQ1 - row stride for Q (complex elements)
 * @param {integer} strideQ2 - column stride for Q (complex elements)
 * @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
 * @param {Complex128Array} Z - right Schur vectors
 * @param {integer} strideZ1 - row stride for Z (complex elements)
 * @param {integer} strideZ2 - column stride for Z (complex elements)
 * @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
 * @param {Complex128Array} WORK - workspace
 * @param {integer} strideWork - stride for WORK (complex elements)
 * @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
 * @param {Float64Array} RWORK - real workspace (length >= N)
 * @param {integer} strideRWork - stride for RWORK
 * @param {NonNegativeInteger} offsetRWork - starting index for RWORK
 * @returns {integer} INFO: 0=success, 1..N=QZ did not converge, N+1..2N=shift failed
 */

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes the eigenvalues of a complex matrix pair (H,T), using alternative indexing semantics.
*
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'` or `'schur'`
* @param {('none'|'initialize'|'update')} compq - `'none'`, `'initialize'`, or `'update'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of matrices H, T, Q, Z
* @param {integer} ilo - start of active block (0-based)
* @param {integer} ihi - end of active block (0-based)
* @param {Complex128Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - row stride for H (complex elements)
* @param {integer} strideH2 - column stride for H (complex elements)
* @param {NonNegativeInteger} offsetH - starting index for H (complex elements)
* @param {Complex128Array} T - upper triangular matrix
* @param {integer} strideT1 - row stride for T (complex elements)
* @param {integer} strideT2 - column stride for T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (complex elements)
* @param {Complex128Array} ALPHA - output eigenvalue numerators
* @param {integer} strideALPHA - stride for ALPHA (complex elements)
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA (complex elements)
* @param {Complex128Array} BETA - output eigenvalue denominators
* @param {integer} strideBETA - stride for BETA (complex elements)
* @param {NonNegativeInteger} offsetBETA - starting index for BETA (complex elements)
* @param {Complex128Array} Q - left Schur vectors
* @param {integer} strideQ1 - row stride for Q (complex elements)
* @param {integer} strideQ2 - column stride for Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {Complex128Array} Z - right Schur vectors
* @param {integer} strideZ1 - row stride for Z (complex elements)
* @param {integer} strideZ2 - column stride for Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @param {Complex128Array} WORK - workspace
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @throws {TypeError} first argument must be one of the following: "eigenvalues", "schur"
* @throws {TypeError} second argument must be one of the following: "initialize", "none", "update"
* @throws {TypeError} third argument must be one of the following: "initialize", "none", "update"
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} fifth argument is invalid (rejected when `( ilo + 1 ) < 1`)
* @throws {RangeError} sixth argument is invalid (rejected when `( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1`)
* @throws {RangeError} `RWORK` must have at least `N` elements from `offsetRWork`
* @returns {integer} INFO: 0=success, 1..N=QZ did not converge, N+1..2N=shift failed
*/
function zhgeqz( job, compq, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	if ( job !== 'eigenvalues' && job !== 'schur' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "eigenvalues", "schur". Value: `%s`.', job ) );
	}
	if ( compq !== 'initialize' && compq !== 'none' && compq !== 'update' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "initialize", "none", "update". Value: `%s`.', compq ) );
	}
	if ( compz !== 'initialize' && compz !== 'none' && compz !== 'update' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "initialize", "none", "update". Value: `%s`.', compz ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `( ilo + 1 ) < 1`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1 ) {
		throw new RangeError( format( 'invalid argument. Sixth argument is invalid (rejected when `( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1`). Value: `%d`.', ihi ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( strideRWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideRWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideRWork ) );
	}
	if ( N === 0 ) {
		return 0;
	}
	// Caller owns the workspace; assert it is a sufficiently large array so an
	// under-sized (or non-array) buffer is a loud RangeError, not a silent NaN
	// from an out-of-bounds read. ZHGEQZ requires WORK length >= max(1,N)
	// (complex elements); here N >= 1.
	const need = N;
	if ( !WORK || ( WORK.length - offsetWork ) < need ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', need, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	const minRWork = N;
	if ( !RWORK || ( RWORK.length - offsetRWork ) < minRWork ) {
		throw new RangeError( format( 'invalid argument. RWORK array must have at least %d elements from offset %d. Provided length: %d.', minRWork, offsetRWork, ( RWORK ) ? RWORK.length : 0 ) );
	}
	return base( job, compq, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, T, strideT1, strideT2, offsetT, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork );
}


// EXPORTS //

export default zhgeqz;
