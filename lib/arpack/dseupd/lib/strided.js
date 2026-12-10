/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Returns the converged Ritz values and (optionally) Ritz vectors for a symmetric eigenproblem from an ARPACK Lanczos factorization.
*
* @param {boolean} rvec - if `true`, compute Ritz vectors; if `false`, compute Ritz values only
* @param {('all'|'partial'|'select')} howmny - `'all'`, `'partial'`, or `'select'` (only `'all'` is implemented)
* @param {Uint8Array} select - logical work array of length `ncv`
* @param {integer} strideSelect - stride length for `select`
* @param {NonNegativeInteger} offsetSelect - starting index for `select`
* @param {Float64Array} d - output array for the Ritz values (length `nev`)
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} z - output matrix of Ritz vectors (N-by-nev when howmny is `'all'`)
* @param {integer} strideZ1 - stride of the first (row) dimension of `z`
* @param {integer} strideZ2 - stride of the second (column) dimension of `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {number} sigma - shift used when the mode is 3, 4, or 5
* @param {('standard'|'generalized')} bmat - `'standard'` for a standard problem, `'generalized'` for a generalized problem
* @param {NonNegativeInteger} N - dimension of the eigenproblem
* @param {('LM'|'SM'|'LA'|'SA'|'BE')} which - eigenvalue selection: `'LM'`, `'SM'`, `'LA'`, `'SA'`, or `'BE'`
* @param {NonNegativeInteger} nev - number of eigenvalues requested
* @param {number} tol - relative accuracy tolerance used by `dsaupd`
* @param {Float64Array} resid - final residual vector (length N)
* @param {integer} strideResid - stride length for `resid`
* @param {NonNegativeInteger} offsetResid - starting index for `resid`
* @param {NonNegativeInteger} ncv - number of Lanczos basis vectors
* @param {Float64Array} v - Lanczos basis matrix (N-by-ncv); overwritten on exit
* @param {integer} strideV1 - stride of the first (row) dimension of `v`
* @param {integer} strideV2 - stride of the second (column) dimension of `v`
* @param {NonNegativeInteger} offsetV - starting index for `v`
* @param {Int32Array} iparam - ARPACK parameter array (`iparam[4]`=nconv, `iparam[6]`=mode)
* @param {integer} strideIparam - stride length for `iparam`
* @param {NonNegativeInteger} offsetIparam - starting index for `iparam`
* @param {Int32Array} ipntr - workspace pointers from `dsaupd` (length 11; in/out), each a 0-based element offset into `workl` (`ipntr[4]`: H, `ipntr[5]`: Ritz values, `ipntr[6]`: Ritz estimates, `ipntr[10]`: work area); on exit `ipntr[3]`, `ipntr[7]`, `ipntr[8]`, `ipntr[9]` hold the 0-based offsets of the next free slot, the Ritz values of the original system, their estimates and the eigenvector matrix of H; the reference's IPNTR is 1-based
* @param {integer} strideIpntr - stride length for `ipntr`
* @param {NonNegativeInteger} offsetIpntr - starting index for `ipntr`
* @param {Float64Array} workd - work array of length `2*N`
* @param {integer} strideWorkd - stride length for `workd`
* @param {NonNegativeInteger} offsetWorkd - starting index for `workd`
* @param {Float64Array} workl - private work array set by `dsaupd` (length `lworkl`); modified on exit
* @param {integer} strideWorkl - stride length for `workl`
* @param {NonNegativeInteger} offsetWorkl - starting index for `workl`
* @param {NonNegativeInteger} lworkl - length of `workl`
* @throws {TypeError} second argument must be one of the following: "all", "partial", "select"
* @throws {TypeError} fourteenth argument must be one of the following: "standard", "generalized"
* @throws {TypeError} sixteenth argument must be one of the following: "LM", "SM", "LA", "SA", "BE"
* @throws {TypeError} `howmny` must be one of `all`, `partial`, or `select`
* @throws {TypeError} `bmat` must be one of `standard` or `generalized`
* @throws {TypeError} `which` must be one of `LM`, `SM`, `LA`, `SA`, or `BE`
* @throws {RangeError} `workd` array must have sufficient length
* @throws {RangeError} `workl` array must have sufficient length
* @returns {integer} info - 0 on success; a negative error code otherwise
*
* @example
* import dseupd from '@rreusser/blahpack/arpack/dseupd';
*
* var ncv = 4;
* var lworkl = ( ncv * ncv ) + ( 8 * ncv );
* var workl = new Float64Array( lworkl );
* var v = new Float64Array( 2 * ncv );
* var z = new Float64Array( 2 * ncv );
* var d = new Float64Array( 2 );
* var resid = new Float64Array( 2 );
* var workd = new Float64Array( 4 );
* var select = new Array( ncv );
* var iparam = [ 0, 0, 0, 0, 0, 0, 1 ];
* var ipntr = [ 0, 0, 0, 44, 0, 8, 12, 0, 0, 0, 32 ];
*
* var info = dseupd.strided( true, 'all', select, 1, 0, d, 1, 0, z, 1, 2, 0, 0.0, 'standard', 2, 'LM', 2, 0.0, resid, 1, 0, ncv, v, 1, 2, 0, iparam, 1, 0, ipntr, 1, 0, workd, 1, 0, workl, 1, 0, lworkl );
* // returns 0
*/
function dseupd( rvec, howmny, select, strideSelect, offsetSelect, d, strideD, offsetD, z, strideZ1, strideZ2, offsetZ, sigma, bmat, N, which, nev, tol, resid, strideResid, offsetResid, ncv, v, strideV1, strideV2, offsetV, iparam, strideIparam, offsetIparam, ipntr, strideIpntr, offsetIpntr, workd, strideWorkd, offsetWorkd, workl, strideWorkl, offsetWorkl, lworkl ) {
	if ( howmny !== 'all' && howmny !== 'partial' && howmny !== 'select' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "all", "partial", "select". Value: `%s`.', howmny ) );
	}
	if ( bmat !== 'standard' && bmat !== 'generalized' ) {
		throw new TypeError( format( 'invalid argument. Fourteenth argument must be one of the following: "standard", "generalized". Value: `%s`.', bmat ) );
	}
	if ( which !== 'LM' && which !== 'SM' && which !== 'LA' && which !== 'SA' && which !== 'BE' ) {
		throw new TypeError( format( 'invalid argument. Sixteenth argument must be one of the following: "LM", "SM", "LA", "SA", "BE". Value: `%s`.', which ) );
	}
	// WORKD and WORKL hold dsaupd's results (ticket 0082): both are always read.
	if ( !workd || ( workd.length - offsetWorkd ) < 2 * N ) {
		throw new RangeError( format( 'invalid argument. workd array must have at least %d elements from offset %d. Provided length: %d.', 2 * N, offsetWorkd, ( workd ) ? workd.length : 0 ) );
	}
	if ( !workl || ( rvec && ( workl.length - offsetWorkl ) < ( ncv * ncv ) + ( 8 * ncv ) ) ) {
		throw new RangeError( format( 'invalid argument. workl array must have at least %d elements from offset %d. Provided length: %d.', ( ncv * ncv ) + ( 8 * ncv ), offsetWorkl, ( workl ) ? workl.length : 0 ) );
	}
	return base( rvec, howmny, select, strideSelect, offsetSelect, d, strideD, offsetD, z, strideZ1, strideZ2, offsetZ, sigma, bmat, N, which, nev, tol, resid, strideResid, offsetResid, ncv, v, strideV1, strideV2, offsetV, iparam, strideIparam, offsetIparam, ipntr, strideIpntr, offsetIpntr, workd, strideWorkd, offsetWorkd, workl, strideWorkl, offsetWorkl, lworkl );
}


// EXPORTS //

export default dseupd;
