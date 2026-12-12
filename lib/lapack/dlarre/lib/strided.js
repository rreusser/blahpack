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
import base from './base.js';


// MAIN //

/**
* Computes the base representations `L*D*L^T` and eigenvalue approximations for the unreduced blocks of a symmetric tridiagonal matrix.
*
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl[0], vu[0]]`; `'index'`: the `il`-th through `iu`-th eigenvalues of the entire matrix
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} vl - in/out (length-1 array): for `range` `'value'`, the lower bound of the interval; on exit for `'all'` and `'index'`, a lower bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {Float64Array} vu - in/out (length-1 array): for `range` `'value'`, the upper bound of the interval; on exit for `'all'` and `'index'`, an upper bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {integer} il - for `range` `'index'`, the 0-based index of the smallest eigenvalue to compute
* @param {integer} iu - for `range` `'index'`, the 0-based index of the largest eigenvalue to compute
* @param {Float64Array} d - in: the `N` diagonal elements of `T`; out: the `N` diagonal elements of the diagonal matrices `D_i`
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - in: the `N-1` subdiagonal elements of `T` in its first `N-1` entries (the `N`-th is not read); out: the subdiagonals of the unit bidiagonal matrices `L_i`, with `e` at the last row of block `i` holding the shift `sigma_i`, length `N`
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {Float64Array} E2 - in: the squares of the subdiagonal elements of `T` in its first `N-1` entries; out: overwritten (split points set to zero), length `N`
* @param {integer} strideE2 - stride length for `E2`
* @param {NonNegativeInteger} offsetE2 - starting index for `E2`
* @param {number} rtol1 - bisection tolerance relative to the eigenvalue gap: an eigenvalue has converged when `|right-left| <= max( rtol1*gap, rtol2*max(|left|,|right|) )`
* @param {number} rtol2 - bisection tolerance relative to the eigenvalue's magnitude
* @param {number} spltol - splitting threshold
* @param {Int32Array} nsplit - output (length-1 array): the number of blocks `T` splits into (not set when `N <= 1`)
* @param {Int32Array} ISPLIT - output: 0-based splitting points: `ISPLIT[k]` is the last row of block `k`, length `N`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {Int32Array} m - output (length-1 array): the number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` entries hold the eigenvalue approximations of the `L_i*D_i*L_i^T`, block by block, ascending within each block, length `N`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - output: the error bound on each eigenvalue in `w`, length `N`
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - output: the separation from the right neighbor of each eigenvalue in `w`, length `N`
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - output: 0-based block number of each eigenvalue in `w` (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - output: 0-based index of each eigenvalue in `w` within its block (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - output: the `N` Gershgorin intervals `[GERS[2i], GERS[2i+1]]` of the original matrix, length `2*N`
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Float64Array} pivmin - output (length-1 array): the minimum pivot in the Sturm sequence for `T`
* @param {Float64Array} WORK - workspace, length `6*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace, length `5*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @throws {TypeError} first argument must be one of the following: "all", "value", "index"
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} `WORK` must have at least `6*N` elements
* @throws {RangeError} `IWORK` must have at least `5*N` elements
* @returns {integer} status code: 0 = success; -1 = `dlarrd` or `dlarrk` failed; -4 = `dlarrb` failed; -5 = `dlasq2` failed; -6 = `dlasq2` returned a negative eigenvalue of a definite representation; 2 = no base representation could be found in `MAXTRY` = 6 tries
*/
function dlarre( range, N, vl, vu, il, iu, d, strideD, offsetD, e, strideE, offsetE, E2, strideE2, offsetE2, rtol1, rtol2, spltol, nsplit, ISPLIT, strideISPLIT, offsetISPLIT, m, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, pivmin, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	if ( range !== 'all' && range !== 'value' && range !== 'index' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "all", "value", "index". Value: `%s`.', range ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	// The reference's WORK has dimension 6*N and IWORK 5*N; N <= 0 is a quick return that needs none:
	if ( N > 0 && WORK.length - offsetWork < 6 * N ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', 6 * N, offsetWork, WORK.length ) );
	}
	if ( N > 0 && IWORK.length - offsetIWork < 5 * N ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', 5 * N, offsetIWork, IWORK.length ) );
	}
	return base( range, N, vl, vu, il, iu, d, strideD, offsetD, e, strideE, offsetE, E2, strideE2, offsetE2, rtol1, rtol2, spltol, nsplit, ISPLIT, strideISPLIT, offsetISPLIT, m, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, pivmin, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork );
}


// EXPORTS //

export default dlarre;
