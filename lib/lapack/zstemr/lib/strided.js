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
import base, { nzcMinimum } from './base.js';


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with the eigenvectors stored in a complex matrix.
*
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: compute eigenvalues only; `'compute-vectors'`: compute eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix `T`; on exit, overwritten
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of `T` in elements `0` to `N-2` (element `N-1` need not be set, and is used as workspace); on exit, overwritten
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - for `range` `'value'`, the lower bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {number} vu - for `range` `'value'`, the upper bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {integer} il - for `range` `'index'`, the 0-based index of the smallest eigenvalue to be returned
* @param {integer} iu - for `range` `'index'`, the 0-based index of the largest eigenvalue to be returned
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Complex128Array} Z - output: for `jobz` `'compute-vectors'`, the first `m[0]` columns hold the orthonormal eigenvectors (column `i` for `w[i]`); for `nzc = -1`, `Z[0]` holds the number of columns needed; not referenced otherwise
* @param {integer} strideZ1 - stride of the first dimension of `Z` (complex elements)
* @param {integer} strideZ2 - stride of the second dimension of `Z` (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (complex elements)
* @param {integer} nzc - number of eigenvectors `Z` can hold; `-1` for a query of the number needed
* @param {Int32Array} ISUPPZ - output: 0-based support of the eigenvectors: column `i` of `Z` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows); referenced only for `jobz` `'compute-vectors'`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Uint8Array} tryrac - in/out (length-1 array): nonzero to check whether the matrix defines its eigenvalues to high relative accuracy and, if so, to compute them to that accuracy; set to `0` on exit when it does not
* @param {Float64Array} WORK - workspace of length `18*N` for `jobz` `'compute-vectors'`, `12*N` otherwise; on exit, `WORK[0]` holds that length
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace of length `10*N` for `jobz` `'compute-vectors'`, `8*N` otherwise; on exit, `IWORK[0]` holds that length
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @throws {TypeError} first argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} second argument must be one of the following: "all", "index", "value"
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} eleventh argument is invalid (rejected when `range === "value" && N > 0 && vu <= vl`)
* @throws {RangeError} twelfth argument is invalid (rejected when `range === "index" && ( ( il + 1 ) < 1 || ( il + 1 ) > N )`)
* @throws {RangeError} thirteenth argument is invalid (rejected when `range === "index" && ( ( iu + 1 ) < ( il + 1 ) || ( iu + 1 ) > N )`)
* @returns {integer} status code: `0` on success; `10+|i|` if `dlarre` failed with status `i`; `20+|i|` if `zlarrv` failed with status `i`
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zstemr from '@rreusser/blahpack/lapack/zstemr';
*
* var d = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
* var e = new Float64Array( [ 1.0, 1.0, 1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Complex128Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
* var WORK = new Float64Array( 72 );
* var IWORK = new Int32Array( 40 );
*
* var info = zstemr.strided( 'compute-vectors', 'all', 4, d, 1, 0, e, 1, 0, 0.0, 0.0, 0, 0, m, w, 1, 0, Z, 1, 4, 0, 4, ISUPPZ, 1, 0, tryrac, WORK, 1, 0, IWORK, 1, 0 );
* // returns 0
*
* // w => Float64Array( [ ~0.2547, ~1.8227, ~3.1773, ~4.7453 ] )
*/
function zstemr( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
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
	if ( nzc !== -1 && nzc < nzcMinimum( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu ) ) {
		throw new RangeError( format( 'invalid argument. Twenty-second argument must be at least the number of eigenvectors computed (`N` for `range` "all", the number of eigenvalues in `(vl, vu]` for "value", `iu-il+1` for "index"), or -1 for a query. Value: `%d`.', nzc ) );
	}
	const minWork = ( jobz === 'compute-vectors' ) ? 18 * N : 12 * N;
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	const minIWork = ( jobz === 'compute-vectors' ) ? 10 * N : 8 * N;
	if ( !IWORK || ( IWORK.length - offsetIWork ) < minIWork ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', minIWork, offsetIWork, ( IWORK ) ? IWORK.length : 0 ) );
	}
	return base( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default zstemr;
