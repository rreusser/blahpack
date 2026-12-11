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

import { isLayout, format, stride2offset } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T`, given `L`, `D` and approximations to its eigenvalues, as the columns of a complex matrix.
*
* @param {Layout} order - storage layout
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (`vl < vu`); with `dol = 1` and `dou = M` it bounds the left gap of the first cluster
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (`vl < vu`); not referenced
* @param {Float64Array} d - on entry, the `N` diagonal elements of `D`; on exit, may be overwritten
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} l - on entry, the `N-1` subdiagonal elements of the unit bidiagonal `L` in elements `0` to `N-2`, and the shift of each block's representation in its last row (`l[ISPLIT[k]]`); on exit, may be overwritten
* @param {integer} strideL - stride length for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based: block `k` ends at row `ISPLIT[k]` (the reference stores 1-based rows)
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues
* @param {integer} dol - 1-based index of the first eigenvector to compute (as in the reference); `1` for all
* @param {integer} dou - 1-based index of the last eigenvector to compute (as in the reference); `M` for all
* @param {number} minrgp - minimum relative gap of an eigenvalue for it to be treated as a singleton
* @param {number} rtol1 - relative tolerance for bisection, with respect to the gap (overridden by `4*eps` unless `dol = 1` and `dou = M`)
* @param {number} rtol2 - relative tolerance for bisection, with respect to the eigenvalue (overridden by `4*eps` unless `dol = 1` and `dou = M`)
* @param {Float64Array} w - on entry, the `M` eigenvalue approximations relative to each block's shift; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues (in/out)
* @param {integer} strideWERR - stride length for `WERR`
* @param {Float64Array} WGAP - separations from each eigenvalue to the next larger one (in/out)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue (the reference stores 1-based)
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {Int32Array} INDEXW - 0-based index of each eigenvalue within its block (the reference stores 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {Float64Array} GERS - the `2*N` Gerschgorin interval endpoints (`GERS[2i]`, `GERS[2i+1]` for row `i`)
* @param {integer} strideGERS - stride length for `GERS`
* @param {Complex128Array} Z - output: the orthonormal eigenvectors, column `i` for eigenvalue `i` (columns `dol-1` to `dou-1` when a subset is requested)
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {Int32Array} ISUPPZ - output: 0-based support of each eigenvector: column `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows)
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {(Float64Array|null)} WORK - workspace of length `12*N`
* @param {(Int32Array|null)} IWORK - workspace of length `7*N`
* @throws {TypeError} first argument must be a valid order
* @returns {integer} status code: `0` on success
*/
function zlarrv( order, N, vl, vu, d, strideD, l, strideL, pivmin, ISPLIT, strideISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, WERR, strideWERR, WGAP, strideWGAP, IBLOCK, strideIBLOCK, INDEXW, strideINDEXW, GERS, strideGERS, Z, LDZ, ISUPPZ, strideISUPPZ, WORK, IWORK ) {
	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	const sz1 = ( order === 'column-major' ) ? 1 : LDZ;
	const sz2 = ( order === 'column-major' ) ? LDZ : 1;
	const od = stride2offset( N, strideD );
	const ol = stride2offset( N, strideL );
	const oisplit = stride2offset( N, strideISPLIT );
	const ow = stride2offset( N, strideW );
	const owerr = stride2offset( N, strideWERR );
	const owgap = stride2offset( N, strideWGAP );
	const oiblock = stride2offset( N, strideIBLOCK );
	const oindexw = stride2offset( N, strideINDEXW );
	const ogers = stride2offset( 2 * N, strideGERS );
	const oisuppz = stride2offset( 2 * Math.max( 1, M ), strideISUPPZ );
	( { WORK, IWORK } = workspace( N, WORK, IWORK ) );
	return strided( N, vl, vu, d, strideD, od, l, strideL, ol, pivmin, ISPLIT, strideISPLIT, oisplit, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, ow, WERR, strideWERR, owerr, WGAP, strideWGAP, owgap, IBLOCK, strideIBLOCK, oiblock, INDEXW, strideINDEXW, oindexw, GERS, strideGERS, ogers, Z, sz1, sz2, 0, ISUPPZ, strideISUPPZ, oisuppz, WORK, 1, 0, IWORK, 1, 0 );
}


// EXPORTS //

export default zlarrv;
