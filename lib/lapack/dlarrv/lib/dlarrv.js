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

import { stride2offset, format, isLayout } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T` given `L`, `D` and approximations to the eigenvalues of `L*D*L^T`.
*
* ## Notes
*
* -   The input eigenvalues (and the root representations in `d` and `l`) should have been computed by `dlarre`.
* -   The index arrays `ISPLIT`, `IBLOCK`, `INDEXW` and `ISUPPZ` are 0-based (the reference's are 1-based); the scalars `dol` and `dou` stay 1-based, as in the reference.
*
* @param {Layout} order - storage layout of `Z`
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (used for the left gap of the first eigenvalue)
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (not used by this implementation)
* @param {Float64Array} d - on entry, the `N` diagonal elements of the diagonal factor `D` of each root representation; may be overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {Float64Array} l - on entry, the subdiagonal elements of the unit bidiagonal factor `L`, with the shift of each block's root representation (from `dlarre`) stored at the block's last element; overwritten on exit
* @param {integer} strideL - stride length for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based (the reference's are 1-based): block `k` ends at row `ISPLIT[k]`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues (`0 <= M <= N`)
* @param {integer} dol - first index (1-based, as in the reference) of the eigenvectors to compute; `1` for all
* @param {integer} dou - last index (1-based, as in the reference) of the eigenvectors to compute; `M` for all
* @param {number} minrgp - minimum relative gap separating clusters from singletons
* @param {number} rtol1 - relative tolerance for bisection with respect to the gap
* @param {number} rtol2 - relative tolerance for bisection with respect to the eigenvalue's magnitude
* @param {Float64Array} w - on entry, the `M` approximate eigenvalues relative to each block's root shift, grouped by block and ascending within a block; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues in `w` (updated on exit)
* @param {integer} strideWERR - stride length for `WERR`
* @param {Float64Array} WGAP - separation of each eigenvalue from its right neighbor (updated on exit)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {Int32Array} IBLOCK - block of each eigenvalue, 0-based (the reference's are 1-based): `IBLOCK[i] = 0` if `w[i]` belongs to the first block
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {Int32Array} INDEXW - index of each eigenvalue within its block, 0-based (the reference's are 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {Float64Array} GERS - the `N` Gershgorin intervals `(GERS[2i], GERS[2i+1])` of the unshifted matrix
* @param {integer} strideGERS - stride length for `GERS`
* @param {Float64Array} Z - output `N`-by-`max(1,M)` matrix: column `i` holds the orthonormal eigenvector of `w[i]`
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {Int32Array} ISUPPZ - output (length `2*max(1,M)`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {(Float64Array|null)} WORK - workspace of length `12*N`
* @param {(Int32Array|null)} IWORK - integer workspace of length `7*N`
* @throws {TypeError} first argument must be a valid order
* @returns {integer} status code: `0` on success; `-1`, `-2` or `-3` if `dlarrb`, `dlarrf` or `dlarrb` (single eigenvalue) signaled a problem; `5` if the Rayleigh quotient iteration failed to converge in `MAXITR` steps
*/
function dlarrv( order, N, vl, vu, d, strideD, l, strideL, pivmin, ISPLIT, strideISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, WERR, strideWERR, WGAP, strideWGAP, IBLOCK, strideIBLOCK, INDEXW, strideINDEXW, GERS, strideGERS, Z, LDZ, ISUPPZ, strideISUPPZ, WORK, IWORK ) { // eslint-disable-line max-len, max-params
	let sz1;
	let sz2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	( { WORK, IWORK } = workspace( N, WORK, IWORK ) );
	if ( order === 'column-major' ) {
		sz1 = 1;
		sz2 = LDZ;
	} else {
		sz1 = LDZ;
		sz2 = 1;
	}
	const od = stride2offset( N, strideD );
	const ol = stride2offset( N, strideL );
	const oISPLIT = stride2offset( N, strideISPLIT );
	const ow = stride2offset( N, strideW );
	const oWERR = stride2offset( N, strideWERR );
	const oWGAP = stride2offset( N, strideWGAP );
	const oIBLOCK = stride2offset( N, strideIBLOCK );
	const oINDEXW = stride2offset( N, strideINDEXW );
	const oGERS = stride2offset( 2 * N, strideGERS );
	const oISUPPZ = stride2offset( 2 * Math.max( 1, M ), strideISUPPZ );
	return strided( N, vl, vu, d, strideD, od, l, strideL, ol, pivmin, ISPLIT, strideISPLIT, oISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, ow, WERR, strideWERR, oWERR, WGAP, strideWGAP, oWGAP, IBLOCK, strideIBLOCK, oIBLOCK, INDEXW, strideINDEXW, oINDEXW, GERS, strideGERS, oGERS, Z, sz1, sz2, 0, ISUPPZ, strideISUPPZ, oISUPPZ, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlarrv;
