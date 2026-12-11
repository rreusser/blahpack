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
import base from './base.js';


// MAIN //

/**
* Complex multishift QR with aggressive early deflation (non-recursive).
*
* @param {boolean} wantt - = `true` : the full Schur form T is required; = `false`: only eigenvalues are required.
* @param {boolean} wantz - = `true` : the matrix of Schur vectors Z is required; = `false`: Schur vectors are not required.
* @param {NonNegativeInteger} N - number of columns
* @param {integer} ilo - it is assumed that H is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 and, if ilo > 0, H(ilo,ilo-1) is zero (0-based).
* @param {NonNegativeInteger} ihi - it is assumed that H is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 and, if ilo > 0, H(ilo,ilo-1) is zero (0-based).
* @param {Complex128Array} H - input matrix
* @param {integer} strideH1 - stride of the first dimension of `H`
* @param {integer} strideH2 - stride of the second dimension of `H`
* @param {NonNegativeInteger} offsetH - starting index for `H`
* @param {Complex128Array} w - input array
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {integer} iloz - specify the rows of Z to which transformations must be applied if WANTZ is `true`. 0 <= iloz <= ilo (0-based).
* @param {integer} ihiz - specify the rows of Z to which transformations must be applied if WANTZ is `true`. 0 <= iloz <= ilo (0-based).
* @param {Complex128Array} Z - input matrix
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Complex128Array} WORK - workspace array of length at least `1` (the reference's effective minimum: it documents `max(1,N)` but neither checks nor needs it, as it caps the deflation window at `LWORK/2` and the shift count at `2*LWORK/3`; with only a few elements it may not converge and returns `info > 0`, as the reference does); the reference's optimum (`max( 3*NSR/2, LWKOPT of ZLAQR2 for the window NWR+1 )`) gives the deflation window and its callees their full room
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {integer} status code (0 = success)
*/
function zlaqr4( wantt, wantz, N, ilo, ihi, H, strideH1, strideH2, offsetH, w, strideW, offsetW, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let need;
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	// The reference's effective minimum, 1 (it documents max(1,N) but neither checks nor needs it): the AED window is capped at NW <= LWORK/2 and the shift count at NS <= 2*LWORK/3 in base.js, and zlaqr2 and its callees adapt to the workspace they get:
	if ( N > 0 ) {
		need = 1;
		if ( !WORK || ( WORK.length - offsetWork ) < need ) {
			throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', need, offsetWork, ( WORK ) ? WORK.length : 0 ) );
		}
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	return base( wantt, wantz, N, ilo, ihi, H, strideH1, strideH2, offsetH, w, strideW, offsetW, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default zlaqr4;
