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
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T` given `L`, `D` and approximations to the eigenvalues of `L*D*L^T`.
*
* ## Notes
*
* -   The input eigenvalues (and the root representations in `d` and `l`) should have been computed by `dlarre`.
* -   The index arrays `ISPLIT`, `IBLOCK`, `INDEXW` and `ISUPPZ` are 0-based (the reference's are 1-based); the scalars `dol` and `dou` stay 1-based, as in the reference.
*
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (used for the left gap of the first eigenvalue)
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (not used by this implementation)
* @param {Float64Array} d - on entry, the `N` diagonal elements of the diagonal factor `D` of each root representation; may be overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} l - on entry, the subdiagonal elements of the unit bidiagonal factor `L`, with the shift of each block's root representation (from `dlarre`) stored at the block's last element; overwritten on exit
* @param {integer} strideL - stride length for `l`
* @param {NonNegativeInteger} offsetL - starting index for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based (the reference's are 1-based): block `k` ends at row `ISPLIT[k]`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues (`0 <= M <= N`)
* @param {integer} dol - first index (1-based, as in the reference) of the eigenvectors to compute; `1` for all
* @param {integer} dou - last index (1-based, as in the reference) of the eigenvectors to compute; `M` for all
* @param {number} minrgp - minimum relative gap separating clusters from singletons
* @param {number} rtol1 - relative tolerance for bisection with respect to the gap
* @param {number} rtol2 - relative tolerance for bisection with respect to the eigenvalue's magnitude
* @param {Float64Array} w - on entry, the `M` approximate eigenvalues relative to each block's root shift, grouped by block and ascending within a block; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues in `w` (updated on exit)
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - separation of each eigenvalue from its right neighbor (updated on exit)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - block of each eigenvalue, 0-based (the reference's are 1-based): `IBLOCK[i] = 0` if `w[i]` belongs to the first block
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - index of each eigenvalue within its block, 0-based (the reference's are 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - the `N` Gershgorin intervals `(GERS[2i], GERS[2i+1])` of the unshifted matrix
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Float64Array} Z - output `N`-by-`max(1,M)` matrix: column `i` holds the orthonormal eigenvector of `w[i]`
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Int32Array} ISUPPZ - output (length `2*max(1,M)`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Float64Array} WORK - workspace of length `12*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace of length `7*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @throws {RangeError} `WORK` must have at least `12 * N` elements from `offsetWork`
* @throws {RangeError} `IWORK` must have at least `7 * N` elements from `offsetIWork`
* @returns {integer} status code: `0` on success; `-1`, `-2` or `-3` if `dlarrb`, `dlarrf` or `dlarrb` (single eigenvalue) signaled a problem; `5` if the Rayleigh quotient iteration failed to converge in `MAXITR` steps
* @example
* import dlarrv from '@rreusser/blahpack/lapack/dlarrv';
*
* // A diagonal 3-by-3 matrix: three 1-by-1 blocks with zero shifts
* var d = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var l = new Float64Array( [ 0.0, 0.0, 0.0 ] );
* var w = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var WERR = new Float64Array( 3 );
* var WGAP = new Float64Array( [ 2.0, 2.0, 0.0 ] );
* var ISPLIT = new Int32Array( [ 0, 1, 2 ] );
* var IBLOCK = new Int32Array( [ 0, 1, 2 ] );
* var INDEXW = new Int32Array( [ 0, 0, 0 ] );
* var GERS = new Float64Array( [ 1.0, 1.0, 3.0, 3.0, 5.0, 5.0 ] );
* var Z = new Float64Array( 9 );
* var ISUPPZ = new Int32Array( 6 );
*
* var info = dlarrv.strided( 3, 0.0, 6.0, d, 1, 0, l, 1, 0, 2.2e-308, ISPLIT, 1, 0, 3, 1, 3, 1.0e-3, 1.0e-8, 1.0e-10, w, 1, 0, WERR, 1, 0, WGAP, 1, 0, IBLOCK, 1, 0, INDEXW, 1, 0, GERS, 1, 0, Z, 1, 3, 0, ISUPPZ, 1, 0, new Float64Array( 36 ), 1, 0, new Int32Array( 21 ), 1, 0 );
* // returns 0
*
* // Z => <Float64Array>[ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]
*/
function dlarrv( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( strideIWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideIWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideIWork ) );
	}
	const minWork = 12 * N;
	if ( !WORK || ( WORK.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, ( WORK ) ? WORK.length : 0 ) );
	}
	const minIWork = 7 * N;
	if ( !IWORK || ( IWORK.length - offsetIWork ) < minIWork ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', minIWork, offsetIWork, ( IWORK ) ? IWORK.length : 0 ) );
	}
	return base( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork  ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlarrv;
