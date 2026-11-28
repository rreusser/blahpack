/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Float64Array from '@stdlib/array/float64/lib/index.js';
import { computeWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgesvd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('all-columns'|'economy'|'overwrite'|'none')} jobu - `'all-columns'`: all M columns of U returned, `'economy'`: first min(M,N) columns, `'overwrite'`: overwrite A, `'none'`: no U
* @param {('all-rows'|'economy'|'overwrite'|'none')} jobvt - `'all-rows'`: all N rows of V^T returned, `'economy'`: first min(M,N) rows, `'overwrite'`: overwrite A, `'none'`: no VT
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {(Float64Array|null)} work - workspace of at least the reference's MINWRK (at most `max( 1, 3*min(M,N) + max(M,N), 5*min(M,N) )`), or `null` to allocate the reference's MAXWRK, which enables the fast QR/LQ paths and the callees' blocked code
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( jobu, jobvt, M, N, work ) {
	if ( work === null || work === void 0 ) {
		// The reference's MAXWRK: the fast QR/LQ paths and the callees' blocked code
		work = new Float64Array( computeWorkSize( jobu, jobvt, M, N ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
