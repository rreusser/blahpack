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

import { isLayout, format, stride2offset } from '../../../util.js';
import strided from './strided.js';


// MAIN //

/**
* Returns the converged Ritz values and (optionally) Ritz vectors for a symmetric eigenproblem from an ARPACK Lanczos factorization.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {boolean} rvec - if `true`, compute Ritz vectors; if `false`, compute Ritz values only
* @param {('all'|'partial'|'select')} howmny - `'all'`, `'partial'`, or `'select'` (only `'all'` is implemented)
* @param {Uint8Array} select - logical work array of length `ncv`
* @param {integer} strideSelect - stride length for `select`
* @param {Float64Array} d - output array for the Ritz values (length `nev`)
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} z - output matrix of Ritz vectors (N-by-nev when howmny is `'all'`)
* @param {PositiveInteger} LDZ - leading dimension of `z`
* @param {number} sigma - shift used when the mode is 3, 4, or 5
* @param {('standard'|'generalized')} bmat - `'standard'` for a standard problem, `'generalized'` for a generalized problem
* @param {NonNegativeInteger} N - dimension of the eigenproblem
* @param {('LM'|'SM'|'LA'|'SA'|'BE')} which - eigenvalue selection: `'LM'`, `'SM'`, `'LA'`, `'SA'`, or `'BE'`
* @param {NonNegativeInteger} nev - number of eigenvalues requested
* @param {number} tol - relative accuracy tolerance used by `dsaupd`
* @param {Float64Array} resid - final residual vector (length N)
* @param {integer} strideResid - stride length for `resid`
* @param {NonNegativeInteger} ncv - number of Lanczos basis vectors
* @param {Float64Array} v - Lanczos basis matrix (N-by-ncv); overwritten on exit
* @param {PositiveInteger} LDV - leading dimension of `v`
* @param {Int32Array} iparam - ARPACK parameter array (`iparam[4]`=nconv, `iparam[6]`=mode)
* @param {integer} strideIparam - stride length for `iparam`
* @param {Int32Array} ipntr - workspace pointers from `dsaupd` (length 11; in/out), each a 0-based element offset into `workl` (`ipntr[4]`: H, `ipntr[5]`: Ritz values, `ipntr[6]`: Ritz estimates, `ipntr[10]`: work area); on exit `ipntr[3]`, `ipntr[7]`, `ipntr[8]`, `ipntr[9]` hold the 0-based offsets of the next free slot, the Ritz values of the original system, their estimates and the eigenvector matrix of H; the reference's IPNTR is 1-based
* @param {integer} strideIpntr - stride length for `ipntr`
* @param {(Float64Array|null)} workd - work array of length `2*N`
* @param {(Float64Array|null)} workl - private work array set by `dsaupd` (length `lworkl`); modified on exit
* @param {NonNegativeInteger} lworkl - length of `workl`
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} third argument must be one of the following: "all", "partial", "select"
* @throws {TypeError} eleventh argument must be one of the following: "standard", "generalized"
* @throws {TypeError} thirteenth argument must be one of the following: "LM", "SM", "LA", "SA", "BE"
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
* var info = dseupd( 'column-major', true, 'all', select, 1, d, 1, z, 2, 0.0, 'standard', 2, 'LM', 2, 0.0, resid, 1, ncv, v, 2, iparam, 1, ipntr, 1, workd, workl, lworkl );
* // returns 0
*/
function dseupd( order, rvec, howmny, select, strideSelect, d, strideD, z, LDZ, sigma, bmat, N, which, nev, tol, resid, strideResid, ncv, v, LDV, iparam, strideIparam, ipntr, strideIpntr, workd, workl, lworkl ) {
	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( howmny !== 'all' && howmny !== 'partial' && howmny !== 'select' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "all", "partial", "select". Value: `%s`.', howmny ) );
	}
	if ( bmat !== 'standard' && bmat !== 'generalized' ) {
		throw new TypeError( format( 'invalid argument. Eleventh argument must be one of the following: "standard", "generalized". Value: `%s`.', bmat ) );
	}
	if ( which !== 'LM' && which !== 'SM' && which !== 'LA' && which !== 'SA' && which !== 'BE' ) {
		throw new TypeError( format( 'invalid argument. Thirteenth argument must be one of the following: "LM", "SM", "LA", "SA", "BE". Value: `%s`.', which ) );
	}
	const sz1 = ( order === 'column-major' ) ? 1 : LDZ;
	const sz2 = ( order === 'column-major' ) ? LDZ : 1;
	const sv1 = ( order === 'column-major' ) ? 1 : LDV;
	const sv2 = ( order === 'column-major' ) ? LDV : 1;
	// strided.js checks workd and workl (CONVENTIONS D5d).
	return strided( rvec, howmny, select, strideSelect, stride2offset( ncv, strideSelect ), d, strideD, stride2offset( nev, strideD ), z, sz1, sz2, 0, sigma, bmat, N, which, nev, tol, resid, strideResid, stride2offset( N, strideResid ), ncv, v, sv1, sv2, 0, iparam, strideIparam, stride2offset( 11, strideIparam ), ipntr, strideIpntr, stride2offset( 11, strideIpntr ), /** @type {Float64Array} */ ( workd ), 1, stride2offset( 2 * N, 1 ), /** @type {Float64Array} */ ( workl ), 1, stride2offset( lworkl, 1 ), lworkl );
}


// EXPORTS //

export default dseupd;
