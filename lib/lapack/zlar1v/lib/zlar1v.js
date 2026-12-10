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
* Computes the (scaled) `r`-th column of the inverse of the submatrix in rows `b1` through `bn` of the tridiagonal matrix `L*D*L^T - lambda*I` (complex eigenvector container).
*
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} b1 - first row of the submatrix, 1-based as in the reference (unlike `ISUPPZ`)
* @param {integer} bn - last row of the submatrix, 1-based as in the reference (unlike `ISUPPZ`)
* @param {number} lambda - shift (approximate eigenvalue)
* @param {Float64Array} D - diagonal of `L*D*L^T`
* @param {integer} strideD - stride length for `D`
* @param {Float64Array} L - sub-diagonal of the unit lower bidiagonal factor
* @param {integer} strideL - stride length for `L`
* @param {Float64Array} LD - element-wise product `L*D`
* @param {integer} strideLD - stride length for `LD`
* @param {Float64Array} LLD - element-wise product `L*D*L`
* @param {integer} strideLLD - stride length for `LLD`
* @param {number} pivmin - minimum pivot in the Sturm sequence
* @param {number} gaptol - tolerance that determines when a column of the inverse has converged
* @param {Complex128Array} Z - output eigenvector (length `N`)
* @param {integer} strideZ - stride length for `Z`
* @param {boolean} wantnc - if `true`, compute `negcnt`
* @param {Int32Array} negcnt - output (length >= 1)
* @param {Float64Array} ztz - output (length >= 1)
* @param {Float64Array} mingma - output (length >= 1)
* @param {Int32Array} r - in/out (length >= 1): 1-based twist index, as in the reference (unlike `ISUPPZ`, which is 0-based); if `0` on input, the routine selects the best twist
* @param {Int32Array} ISUPPZ - output (length >= 2): 0-based support of `Z`: `ISUPPZ[0]` and `ISUPPZ[1]` are the first and last nonzero rows (the reference stores 1-based rows; unlike `ISUPPZ`, the scalars `b1`, `bn` and `r` keep the reference's 1-origin)
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {Float64Array} nrminv - output (length >= 1)
* @param {Float64Array} resid - output (length >= 1)
* @param {Float64Array} rqcorr - output (length >= 1)
* @param {(Float64Array|null)} WORK - workspace (length >= 4*N)
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {Int32Array}
*/
function zlar1v( N, b1, bn, lambda, D, strideD, L, strideL, LD, strideLD, LLD, strideLLD, pivmin, gaptol, Z, strideZ, wantnc, negcnt, ztz, mingma, r, ISUPPZ, strideISUPPZ, nrminv, resid, rqcorr, WORK ) {
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	const oD = stride2offset( N, strideD );
	const oL = stride2offset( N - 1, strideL );
	const oLD = stride2offset( N - 1, strideLD );
	const oLLD = stride2offset( N - 1, strideLLD );
	const oZ = stride2offset( N, strideZ );
	( { WORK } = workspace( N, WORK ) );
	const oISUPPZ = stride2offset( 2, strideISUPPZ );
	return strided( N, b1, bn, lambda, D, strideD, oD, L, strideL, oL, LD, strideLD, oLD, LLD, strideLLD, oLLD, pivmin, gaptol, Z, strideZ, oZ, wantnc, negcnt, ztz, mingma, r, ISUPPZ, strideISUPPZ, oISUPPZ, nrminv, resid, rqcorr, WORK, 1, 0 );
}


// EXPORTS //

export default zlar1v;
