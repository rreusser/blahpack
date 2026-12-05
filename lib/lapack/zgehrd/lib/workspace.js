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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const NBMAX = 64;
const TSIZE = 4160; // size of the T part of WORK used by `base.js` (LDT*NBMAX = 65*64)


// MAIN //

/**
* Allocates each workspace array `zgehrd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {integer} ilo - lower index of the balanced matrix (1-based)
* @param {integer} ihi - upper index of the balanced matrix (1-based)
* @param {(Complex128Array|null)} WORK - workspace, or `null` to allocate the optimum; length at least `max( 1, N )`. For optimum performance it should hold `N*NB + TSIZE` elements (TSIZE = 4160), which enables the blocked path
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, ilo, ihi, WORK ) {
	if ( WORK === null ) {
		// Reference optimum LWKOPT = N*NB + TSIZE (enables the blocked path):
		const NB = Math.min( NBMAX, ilaenv( 1, 'ZGEHRD', ' ', N, ilo, ihi, -1 ) );
		WORK = new Complex128Array( ( N * NB ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
