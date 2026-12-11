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

import format from '@stdlib/string/format/lib/index.js';
import base from './base.js';


// MAIN //

/**
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T`, given `L`, `D` and approximations to its eigenvalues, as the columns of a complex matrix.
*
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (`vl < vu`); with `dol = 1` and `dou = M` it bounds the left gap of the first cluster
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (`vl < vu`); not referenced
* @param {Float64Array} d - on entry, the `N` diagonal elements of `D`; on exit, may be overwritten
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} l - on entry, the `N-1` subdiagonal elements of the unit bidiagonal `L` in elements `0` to `N-2`, and the shift of each block's representation in its last row (`l[ISPLIT[k]]`); on exit, may be overwritten
* @param {integer} strideL - stride length for `l`
* @param {NonNegativeInteger} offsetL - starting index for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based: block `k` ends at row `ISPLIT[k]` (the reference stores 1-based rows)
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues
* @param {integer} dol - 1-based index of the first eigenvector to compute (as in the reference); `1` for all
* @param {integer} dou - 1-based index of the last eigenvector to compute (as in the reference); `M` for all
* @param {number} minrgp - minimum relative gap of an eigenvalue for it to be treated as a singleton
* @param {number} rtol1 - relative tolerance for bisection, with respect to the gap (overridden by `4*eps` unless `dol = 1` and `dou = M`)
* @param {number} rtol2 - relative tolerance for bisection, with respect to the eigenvalue (overridden by `4*eps` unless `dol = 1` and `dou = M`)
* @param {Float64Array} w - on entry, the `M` eigenvalue approximations relative to each block's shift; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues (in/out)
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - separations from each eigenvalue to the next larger one (in/out)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue (the reference stores 1-based)
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - 0-based index of each eigenvalue within its block (the reference stores 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - the `2*N` Gerschgorin interval endpoints (`GERS[2i]`, `GERS[2i+1]` for row `i`)
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Complex128Array} Z - output: the orthonormal eigenvectors, column `i` for eigenvalue `i` (columns `dol-1` to `dou-1` when a subset is requested)
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Int32Array} ISUPPZ - output: 0-based support of each eigenvector: column `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows)
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Float64Array} WORK - workspace of length `12*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace of length `7*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @throws {RangeError} `WORK` must have at least `12 * N` elements from `offsetWork`
* @throws {RangeError} `IWORK` must have at least `7 * N` elements from `offsetIWork`
* @returns {integer} status code (0 = success)
*/
function zlarrv( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	const minWork = 12 * N;
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	const minIWork = 7 * N;
	if ( !IWORK || ( IWORK.length - offsetIWork ) < minIWork ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', minIWork, offsetIWork, ( IWORK ) ? IWORK.length : 0 ) );
	}
	return base( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default zlarrv;
