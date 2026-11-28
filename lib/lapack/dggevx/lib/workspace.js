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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';
import Uint8Array from '@stdlib/array/uint8/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dggevx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('none'|'permute'|'scale'|'both')} balanc - balancing option (`'none'`, `'permute'`, `'scale'`, or `'both'`)
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {('none'|'eigenvalues'|'right-vectors'|'both')} sense - reciprocal condition numbers to compute (`'none'`, `'eigenvalues'`, `'right-vectors'`, or `'both'`)
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Float64Array|null)} work - real workspace of length at least `2*N` if `balanc` is 'none' or 'permute' and no eigenvectors are computed, else `6*N`; at least `10*N` if `sense` is 'eigenvalues' or 'both'; at least `2*N*(N+4)+16` if `sense` is 'right-vectors' or 'both' (all at least 1). For optimal performance at least `max( minimum, N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N + N*NB` with the dormqr optimum's T part, which enables the blocked QR steps; or `null` to allocate the optimal size
* @param {(Int32Array|null)} iwork - caller-provided integer workspace of length max(1,N+6), or `null` to auto-allocate; not referenced when sense='none' or 'eigenvalues'
* @param {(Uint8Array|null)} bwork - caller-provided logical workspace of length max(1,N), or `null` to auto-allocate; not referenced when sense='none'
* @returns {{work: Float64Array, iwork: Int32Array, bwork: Uint8Array}} the workspace arrays (`work`, `iwork`, `bwork`), each as given or newly allocated
*/
function workspace( balanc, jobvl, jobvr, sense, N, work, iwork, bwork ) {
	let lwork;

	const wantse = ( sense === 'eigenvalues' );
	const wantsv = ( sense === 'right-vectors' );
	const wantsb = ( sense === 'both' );
	// Auto-allocate workspace arrays when null or not provided:
	if ( work === null || work === void 0 ) {
		lwork = ( ( balanc === 'none' || balanc === 'permute' ) && jobvl !== 'compute-vectors' && jobvr !== 'compute-vectors' ) ? 2 * N : 6 * N;
		if ( wantse || wantsb ) {
			lwork = 10 * N;
		}
		if ( wantsv || wantsb ) {
			lwork = max( lwork, ( 2 * N * ( N + 4 ) ) + 16 );
		}
		work = new Float64Array( computeOptimalWorkSize( jobvl, N, lwork ) );
	}
	if ( iwork === null || iwork === void 0 ) {
		iwork = new Int32Array( max( 1, N + 6 ) );
	}
	if ( bwork === null || bwork === void 0 ) {
		bwork = new Uint8Array( max( 1, N ) );
	}
	return {
		'work': work,
		'iwork': iwork,
		'bwork': bwork
	};
}


// EXPORTS //

export default workspace;
