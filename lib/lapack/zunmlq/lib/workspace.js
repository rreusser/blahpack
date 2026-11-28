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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const NBMAX = 64; // The reference's PARAMETER
const TSIZE = ( NBMAX + 1 ) * NBMAX; // The T part of WORK (LDT = NBMAX+1)


// MAIN //

/**
* Allocates each workspace array `zunmlq` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from left, `'right'` from right
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'` for Q, `'conjugate-transpose'` for Q^H
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {(Complex128Array|null)} WORK - workspace, or `null` to allocate the optimal size internally; length at least `max(1,N)` if `side='left'` and `max(1,M)` if `side='right'` (complex elements). For optimum performance it should hold `nw*NB + TSIZE` complex elements (`nw` the minimum, NB from ILAENV, TSIZE = 65*64 = 4160), which enables the blocked path
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, trans, M, N, K, WORK ) {
	// Allocate WORK if the caller passed null; size matches the base-layer partition (main scratch + block-reflector T).
	if ( WORK === null ) {
		// LAPACKE-style convenience: allocate the reference's optimal workspace (LWKOPT = nw*NB + TSIZE, NB from ILAENV, TSIZE = 65*64), which enables the blocked path:
		const nw = ( side === 'left' ) ? max( 1, N ) : max( 1, M );
		const nb = Math.min( NBMAX, ilaenv( 1, 'ZUNMLQ', side.charAt( 0 ).toUpperCase() + trans.charAt( 0 ).toUpperCase(), M, N, K, -1 ) );
		WORK = new Complex128Array( ( nw * nb ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
