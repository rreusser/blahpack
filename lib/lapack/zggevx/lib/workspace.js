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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';
import Uint8Array from '@stdlib/array/uint8/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// FUNCTIONS //

/**
* Returns the minimum complex WORK length required by zggevx.
*
* @private
* @param {string} sense - condition-number selector
* @param {NonNegativeInteger} N - matrix order
* @returns {PositiveInteger} minimum length
*/
function minWorkLength( sense, N ) {
	let need;
	if ( N === 0 ) {
		return 1;
	}
	// The reference's minimum (ZGGEVX's MINWRK):
	need = 2 * N;
	if ( sense === 'eigenvalues' ) {
		need = 4 * N;
	} else if ( sense === 'right-vectors' || sense === 'both' ) {
		need = 2 * N * ( N + 1 );
	}
	return need;
}


// MAIN //

/**
* Allocates each workspace array `zggevx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('none'|'permute'|'scale'|'both')} balanc - `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {('no-vectors'|'compute-vectors')} jobvl - `'no-vectors'` or `'compute-vectors'`
* @param {('none'|'eigenvalues'|'right-vectors'|'both')} sense - `'none'`, `'eigenvalues'`, `'right-vectors'`, or `'both'`
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Complex128Array|null)} WORK - complex workspace of length at least `max(1,2*N)`, `max(1,4*N)` if `sense` is 'eigenvalues', `max(1,2*N*N+2*N)` if 'right-vectors' or 'both'; for optimal performance at least `max( minimum, N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N + N*NB` with the zunmqr optimum's T part, which enables the blocked QR steps; or `null` to allocate the optimal size
* @param {(Float64Array|null)} RWORK - real workspace; length >= 6*N if `balanc` is 'scale' or 'both', else >= 2*N; if `null`, allocated internally
* @param {(Int32Array|null)} IWORK - integer workspace; length >= `N+2` (the reference's declared extent; referenced only if `sense` is 'right-vectors' or 'both'); if `null`, allocated internally
* @param {(Uint8Array|null)} BWORK - boolean workspace; length >= N (the reference's declared extent; referenced only if `sense` is not 'none'); if `null`, allocated internally
* @returns {{WORK: Complex128Array, RWORK: Float64Array, IWORK: Int32Array, BWORK: Uint8Array}} the workspace arrays (`WORK`, `RWORK`, `IWORK`, `BWORK`), each as given or newly allocated
*/
function workspace( balanc, jobvl, sense, N, WORK, RWORK, IWORK, BWORK ) {
	const minWork = minWorkLength( sense, N );
	const minRWork = ( balanc === 'scale' || balanc === 'both' ) ? Math.max( 1, 6 * N ) : Math.max( 1, 2 * N );
	const minIWork = N + 2;
	const minBWork = N;
	if ( WORK === null ) {
		WORK = new Complex128Array( computeOptimalWorkSize( jobvl, N, minWork ) );
	}
	if ( RWORK === null ) {
		RWORK = new Float64Array( minRWork );
	}
	if ( IWORK === null ) {
		IWORK = new Int32Array( Math.max( 1, minIWork ) );
	}
	if ( BWORK === null ) {
		BWORK = new Uint8Array( Math.max( 1, minBWork ) );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'IWORK': IWORK,
		'BWORK': BWORK
	};
}


// EXPORTS //

export default workspace;
