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

import { isLayout, format, stride2offset } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with the eigenvectors stored in a complex matrix.
*
* @param {Layout} order - storage layout
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: compute eigenvalues only; `'compute-vectors'`: compute eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix `T`; on exit, overwritten
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of `T` in elements `0` to `N-2` (element `N-1` need not be set, and is used as workspace); on exit, overwritten
* @param {integer} strideE - stride length for `e`
* @param {number} vl - for `range` `'value'`, the lower bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {number} vu - for `range` `'value'`, the upper bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {integer} il - for `range` `'index'`, the 0-based index of the smallest eigenvalue to be returned
* @param {integer} iu - for `range` `'index'`, the 0-based index of the largest eigenvalue to be returned
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order
* @param {integer} strideW - stride length for `w`
* @param {Complex128Array} Z - output: for `jobz` `'compute-vectors'`, the first `m[0]` columns hold the orthonormal eigenvectors (column `i` for `w[i]`); for `nzc = -1`, `Z[0]` holds the number of columns needed; not referenced otherwise
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {integer} nzc - number of eigenvectors `Z` can hold; `-1` for a query of the number needed
* @param {Int32Array} ISUPPZ - output: 0-based support of the eigenvectors: column `i` of `Z` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows); referenced only for `jobz` `'compute-vectors'`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {Uint8Array} tryrac - in/out (length-1 array): nonzero to check whether the matrix defines its eigenvalues to high relative accuracy and, if so, to compute them to that accuracy; set to `0` on exit when it does not
* @param {(Float64Array|null)} WORK - workspace of length `18*N` for `jobz` `'compute-vectors'`, `12*N` otherwise; on exit, `WORK[0]` holds that length
* @param {(Int32Array|null)} IWORK - workspace of length `10*N` for `jobz` `'compute-vectors'`, `8*N` otherwise; on exit, `IWORK[0]` holds that length
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} third argument must be one of the following: "all", "index", "value"
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} tenth argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`)
* @throws {RangeError} eleventh argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`)
* @throws {RangeError} twelfth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`)
* @throws {RangeError} seventeenth argument is invalid (column-major: rejected when `LDZ < 1 || ( jobz === "compute-vectors" && LDZ < N )`)
* @returns {integer} status code: `0` on success; `10+|i|` if `dlarre` failed with status `i`; `20+|i|` if `zlarrv` failed with status `i`
*/
function zstemr( order, jobz, range, N, d, strideD, e, strideE, vl, vu, il, iu, m, w, strideW, Z, LDZ, nzc, ISUPPZ, strideISUPPZ, tryrac, WORK, IWORK ) { // eslint-disable-line max-len, max-params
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

export default zstemr;
