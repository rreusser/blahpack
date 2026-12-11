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

import { format, stride2offset } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes the base representations `L*D*L^T` and eigenvalue approximations for the unreduced blocks of a symmetric tridiagonal matrix.
*
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl[0], vu[0]]`; `'index'`: the `il`-th through `iu`-th eigenvalues of the entire matrix
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} vl - in/out (length-1 array): for `range` `'value'`, the lower bound of the interval; on exit for `'all'` and `'index'`, a lower bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {Float64Array} vu - in/out (length-1 array): for `range` `'value'`, the upper bound of the interval; on exit for `'all'` and `'index'`, an upper bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {integer} il - for `range` `'index'`, the 1-based index of the smallest eigenvalue to compute
* @param {integer} iu - for `range` `'index'`, the 1-based index of the largest eigenvalue to compute
* @param {Float64Array} d - in: the `N` diagonal elements of `T`; out: the `N` diagonal elements of the diagonal matrices `D_i`
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} e - in: the `N-1` subdiagonal elements of `T` in its first `N-1` entries (the `N`-th is not read); out: the subdiagonals of the unit bidiagonal matrices `L_i`, with `e` at the last row of block `i` holding the shift `sigma_i`, length `N`
* @param {integer} strideE - stride length for `e`
* @param {Float64Array} E2 - in: the squares of the subdiagonal elements of `T` in its first `N-1` entries; out: overwritten (split points set to zero), length `N`
* @param {integer} strideE2 - stride length for `E2`
* @param {number} rtol1 - bisection tolerance relative to the eigenvalue gap: an eigenvalue has converged when `|right-left| <= max( rtol1*gap, rtol2*max(|left|,|right|) )`
* @param {number} rtol2 - bisection tolerance relative to the eigenvalue's magnitude
* @param {number} spltol - splitting threshold
* @param {Int32Array} nsplit - output (length-1 array): the number of blocks `T` splits into (not set when `N <= 1`)
* @param {Int32Array} ISPLIT - output: 0-based splitting points: `ISPLIT[k]` is the last row of block `k`, length `N`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {Int32Array} m - output (length-1 array): the number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` entries hold the eigenvalue approximations of the `L_i*D_i*L_i^T`, block by block, ascending within each block, length `N`
* @param {integer} strideW - stride length for `w`
* @param {Float64Array} WERR - output: the error bound on each eigenvalue in `w`, length `N`
* @param {integer} strideWERR - stride length for `WERR`
* @param {Float64Array} WGAP - output: the separation from the right neighbor of each eigenvalue in `w`, length `N`
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {Int32Array} IBLOCK - output: 0-based block number of each eigenvalue in `w` (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {Int32Array} INDEXW - output: 0-based index of each eigenvalue in `w` within its block (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {Float64Array} GERS - output: the `N` Gershgorin intervals `[GERS[2i], GERS[2i+1]]` of the original matrix, length `2*N`
* @param {integer} strideGERS - stride length for `GERS`
* @param {Float64Array} pivmin - output (length-1 array): the minimum pivot in the Sturm sequence for `T`
* @param {(Float64Array|null)} WORK - workspace, length `6*N`; if `null`, allocated internally
* @param {(Int32Array|null)} IWORK - integer workspace, length `5*N`; if `null`, allocated internally
* @throws {TypeError} first argument must be one of the following: "all", "value", "index"
* @throws {RangeError} second argument must be a nonnegative integer
* @returns {integer} status code: 0 = success; -1 = `dlarrd` or `dlarrk` failed; -4 = `dlarrb` failed; -5 = `dlasq2` failed; -6 = `dlasq2` returned a negative eigenvalue of a definite representation; 2 = no base representation could be found in `MAXTRY` = 6 tries
*/
function dlarre( range, N, vl, vu, il, iu, d, strideD, e, strideE, E2, strideE2, rtol1, rtol2, spltol, nsplit, ISPLIT, strideISPLIT, m, w, strideW, WERR, strideWERR, WGAP, strideWGAP, IBLOCK, strideIBLOCK, INDEXW, strideINDEXW, GERS, strideGERS, pivmin, WORK, IWORK ) {
	if ( range !== 'all' && range !== 'value' && range !== 'index' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "all", "value", "index". Value: `%s`.', range ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	const od = stride2offset( N, strideD );
	const oe = stride2offset( N, strideE );
	const oE2 = stride2offset( N, strideE2 );
	const oISPLIT = stride2offset( N, strideISPLIT );
	const ow = stride2offset( N, strideW );
	const oWERR = stride2offset( N, strideWERR );
	const oWGAP = stride2offset( N, strideWGAP );
	const oIBLOCK = stride2offset( N, strideIBLOCK );
	const oINDEXW = stride2offset( N, strideINDEXW );
	const oGERS = stride2offset( 2 * N, strideGERS );
	( { WORK, IWORK } = workspace( N, WORK, IWORK ) );
	return strided( range, N, vl, vu, il, iu, d, strideD, od, e, strideE, oe, E2, strideE2, oE2, rtol1, rtol2, spltol, nsplit, ISPLIT, strideISPLIT, oISPLIT, m, w, strideW, ow, WERR, strideWERR, oWERR, WGAP, strideWGAP, oWGAP, IBLOCK, strideIBLOCK, oIBLOCK, INDEXW, strideINDEXW, oINDEXW, GERS, strideGERS, oGERS, pivmin, WORK, 1, 0, IWORK, 1, 0 );
}


// EXPORTS //

export default dlarre;
