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

import { format } from '../../../util.js';
import base, { computeNzcmin } from './base.js';


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm (Multiple Relatively Robust Representations).
*
* ## Notes
*
* -   The index array `ISUPPZ` is 0-based (the reference's is 1-based).
* -   `m` (number of eigenvalues found) is a length-1 `Int32Array` output; `tryrac` is a length-1 `Uint8Array` input/output flag (nonzero means true).
* -   `nzc = -1` is the reference's `Z`-column query: the routine writes the minimum number of columns of `Z` to the first element of `Z`, the minimum workspace lengths to `WORK[offsetWork]` and `IWORK[offsetIWork]`, and returns.
*
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: eigenvalues only; `'compute-vectors'`: eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix; overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of the tridiagonal matrix in its first `N-1` entries (the `N`-th is workspace); overwritten on exit
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - lower bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {number} vu - upper bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {integer} il - 0-based index of the smallest eigenvalue to compute (`range = 'index'`)
* @param {integer} iu - 0-based index of the largest eigenvalue to compute (`range = 'index'`)
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order, length `N`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} Z - output `N`-by-`nzc` matrix: with `jobz = 'compute-vectors'`, its first `m[0]` columns hold the orthonormal eigenvectors; with `nzc = -1`, its first element receives the minimum number of columns
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {integer} nzc - number of columns of `Z` (at least the number of eigenvalues wanted), or `-1` to query it
* @param {Int32Array} ISUPPZ - output (length `2*max(1,m[0])`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Uint8Array} tryrac - input/output (length-1 array): on entry, nonzero to try to compute the eigenvalues to high relative accuracy when the matrix defines them so; on exit, `0` if the matrix does not define its eigenvalues to high relative accuracy (only for `N > 2`)
* @param {Float64Array} WORK - workspace of length `18*N` with `jobz = 'compute-vectors'`, else `12*N`; on exit, `WORK[offsetWork]` holds that length
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace of length `10*N` with `jobz = 'compute-vectors'`, else `8*N`; on exit, `IWORK[offsetIWork]` holds that length
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @throws {TypeError} first argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} second argument must be one of the following: "all", "index", "value"
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} eleventh argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`)
* @throws {RangeError} twelfth argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`)
* @throws {RangeError} thirteenth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`)
* @throws {RangeError} `strideWork` must be 1
* @throws {RangeError} `strideIWork` must be 1
* @throws {RangeError} WORK array must have at least the documented length
* @throws {RangeError} IWORK array must have at least the documented length
* @throws {RangeError} `nzc` must be at least the number of eigenvectors wanted (or -1)
* @returns {integer} status code: `0` on success; `10 + |iinfo|` when `dlarre` failed with status `iinfo`; `20 + |iinfo|` when `dlarrv` failed with status `iinfo` (e.g. `22` when `dlarrf` finds no new representation for a cluster)
*
* @example
* import { strided as dstemr } from '@rreusser/blahpack/lapack/dstemr';
*
* var d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
* var e = new Float64Array( [ -1.0, -1.0, -1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Float64Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
* var WORK = new Float64Array( 72 );
* var IWORK = new Int32Array( 40 );
*
* var info = dstemr( 'compute-vectors', 'all', 4, d, 1, 0, e, 1, 0, 0.0, 0.0, 0, 0, m, w, 1, 0, Z, 1, 4, 0, 4, ISUPPZ, 1, 0, tryrac, WORK, 1, 0, IWORK, 1, 0 );
* // returns 0
*
* // w => <Float64Array>[ ~0.382, ~1.382, ~2.618, ~3.618 ]
*/
function dstemr( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	let nzcmin;
	if ( jobz !== 'no-vectors' && jobz !== 'compute-vectors' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "no-vectors", "compute-vectors". Value: `%s`.', jobz ) );
	}
	if ( range !== 'all' && range !== 'index' && range !== 'value' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "all", "index", "value". Value: `%s`.', range ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( range === 'value' && N > 0 && vu <= vl ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`). Value: `%s`.', vu ) );
	}
	if ( range === 'index' && ( ( il + 1 ) < 1 || ( il + 1 ) > N ) ) {
		throw new RangeError( format( 'invalid argument. Twelfth argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`). Value: `%d`.', il ) );
	}
	if ( range === 'index' && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N ) ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`). Value: `%d`.', iu ) );
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( strideIWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideIWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideIWork ) );
	}
	const minWork = ( ( jobz === 'compute-vectors' ) ? 18 : 12 ) * N;
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	const minIWork = ( ( jobz === 'compute-vectors' ) ? 10 : 8 ) * N;
	if ( !IWORK || ( IWORK.length - offsetIWork ) < minIWork ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', minIWork, offsetIWork, ( IWORK ) ? IWORK.length : 0 ) );
	}
	if ( nzc !== -1 ) {
		nzcmin = computeNzcmin( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu );
		if ( nzc < nzcmin ) {
			throw new RangeError( format( 'invalid argument. `nzc` must be at least the number of eigenvectors wanted (%d) or -1. Value: `%d`.', nzcmin, nzc ) );
		}
	}
	return base( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default dstemr;
