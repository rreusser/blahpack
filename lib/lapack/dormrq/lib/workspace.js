/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const NBMAX = 64; // The reference's PARAMETER
const TSIZE = ( NBMAX + 1 ) * NBMAX; // The T part of WORK (LDT = NBMAX+1)


// MAIN //

/**
* Allocates each workspace array `dormrq` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'`: apply Q or Q**T from the Left; `'right'`: apply Q or Q**T from the Right.
* @param {('no-transpose'|'transpose')} trans - `'no-transpose'`: No transpose, apply Q; `'transpose'`: Transpose, apply Q**T.
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {NonNegativeInteger} K - the number of elementary reflectors whose product defines the matrix Q.
* @param {(Float64Array|null)} WORK - workspace, or `null` to allocate the optimal size internally; length at least `max(1,N)` if `side='left'` and `max(1,M)` if `side='right'` (elements). For optimum performance it should hold `nw*NB + TSIZE` elements (`nw` the minimum, NB from ILAENV, TSIZE = 65*64 = 4160), which enables the blocked path
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, trans, M, N, K, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// LAPACKE-style convenience: allocate the reference's optimal workspace (LWKOPT = nw*NB + TSIZE, NB from ILAENV, TSIZE = 65*64), which enables the blocked path:
		const nw = ( side === 'left' ) ? max( 1, N ) : max( 1, M );
		const nb = Math.min( NBMAX, ilaenv( 1, 'DORMRQ', side.charAt( 0 ).toUpperCase() + trans.charAt( 0 ).toUpperCase(), M, N, K, -1 ) );
		WORK = new Float64Array( ( nw * nb ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
