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
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm (Multiple Relatively Robust Representations).
*
* ## Notes
*
* -   The index array `ISUPPZ` is 0-based (the reference's is 1-based).
* -   `m` (number of eigenvalues found) is a length-1 `Int32Array` output; `tryrac` is a length-1 `Uint8Array` input/output flag (nonzero means true).
* -   `nzc = -1` is the reference's `Z`-column query: the routine writes the minimum number of columns of `Z` to the first element of `Z`, the minimum workspace lengths to the first elements of `WORK` and `IWORK`, and returns.
*
* @param {Layout} order - storage layout (`'row-major'` or `'column-major'`)
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: eigenvalues only; `'compute-vectors'`: eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix; overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of the tridiagonal matrix in its first `N-1` entries (the `N`-th is workspace); overwritten on exit
* @param {integer} strideE - stride length for `e`
* @param {number} vl - lower bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {number} vu - upper bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {integer} il - 0-based index of the smallest eigenvalue to compute (`range = 'index'`)
* @param {integer} iu - 0-based index of the largest eigenvalue to compute (`range = 'index'`)
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order, length `N`
* @param {integer} strideW - stride length for `w`
* @param {Float64Array} Z - output `N`-by-`nzc` matrix: with `jobz = 'compute-vectors'`, its first `m[0]` columns hold the orthonormal eigenvectors; with `nzc = -1`, its first element receives the minimum number of columns
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {integer} nzc - number of columns of `Z` (at least the number of eigenvalues wanted), or `-1` to query it
* @param {Int32Array} ISUPPZ - output (length `2*max(1,m[0])`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {Uint8Array} tryrac - input/output (length-1 array): on entry, nonzero to try to compute the eigenvalues to high relative accuracy when the matrix defines them so; on exit, `0` if the matrix does not define its eigenvalues to high relative accuracy (only for `N > 2`)
* @param {(Float64Array|null)} WORK - workspace of length `18*N` with `jobz = 'compute-vectors'`, else `12*N`; if `null`, one is allocated; on exit, its first element holds that length
* @param {(Int32Array|null)} IWORK - integer workspace of length `10*N` with `jobz = 'compute-vectors'`, else `8*N`; if `null`, one is allocated; on exit, its first element holds that length
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} third argument must be one of the following: "all", "index", "value"
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} tenth argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`)
* @throws {RangeError} eleventh argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`)
* @throws {RangeError} twelfth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`)
* @throws {RangeError} seventeenth argument is invalid (column-major: rejected when `LDZ < 1 || ( jobz === "compute-vectors" && LDZ < N )`)
* @returns {integer} status code: `0` on success; `10 + |iinfo|` when `dlarre` failed with status `iinfo`; `20 + |iinfo|` when `dlarrv` failed with status `iinfo` (e.g. `22` when `dlarrf` finds no new representation for a cluster)
*/
function dstemr( order, jobz, range, N, d, strideD, e, strideE, vl, vu, il, iu, m, w, strideW, Z, LDZ, nzc, ISUPPZ, strideISUPPZ, tryrac, WORK, IWORK ) { // eslint-disable-line max-len, max-params
	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( jobz !== 'no-vectors' && jobz !== 'compute-vectors' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "no-vectors", "compute-vectors". Value: `%s`.', jobz ) );
	}
	if ( range !== 'all' && range !== 'index' && range !== 'value' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "all", "index", "value". Value: `%s`.', range ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( range === 'value' && N > 0 && vu <= vl ) {
		throw new RangeError( format( 'invalid argument. Tenth argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`). Value: `%s`.', vu ) );
	}
	if ( range === 'index' && ( ( il + 1 ) < 1 || ( il + 1 ) > N ) ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`). Value: `%d`.', il ) );
	}
	if ( range === 'index' && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N ) ) {
		throw new RangeError( format( 'invalid argument. Twelfth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`). Value: `%d`.', iu ) );
	}
	if ( order === 'column-major' && ( LDZ < 1 || ( jobz === 'compute-vectors' && LDZ < N ) ) ) {
		throw new RangeError( format( 'invalid argument. Seventeenth argument is invalid (column-major: rejected when `LDZ < 1 || ( jobz === "compute-vectors" && LDZ < N )`). Value: `%d`.', LDZ ) );
	}
	const sz1 = ( order === 'column-major' ) ? 1 : LDZ;
	const sz2 = ( order === 'column-major' ) ? LDZ : 1;
	const od = stride2offset( N, strideD );
	const oe = stride2offset( N, strideE );
	const ow = stride2offset( N, strideW );
	const oisuppz = stride2offset( 2 * Math.max( 1, ( range === 'index' ) ? iu - il + 1 : N ), strideISUPPZ );
	( { WORK, IWORK } = workspace( jobz, N, WORK, IWORK ) );
	return strided( jobz, range, N, d, strideD, od, e, strideE, oe, vl, vu, il, iu, m, w, strideW, ow, Z, sz1, sz2, 0, nzc, ISUPPZ, strideISUPPZ, oisuppz, tryrac, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
}


// EXPORTS //

export default dstemr;
