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

import dlartgp from './../../dlartgp/lib/base.js';


// VARIABLES //

// `THRESH = DLAMCH('E')` — machine epsilon in LAPACK convention for IEEE 754 double precision.
const THRESH = 1.1102230246251565e-16;


// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const CS_OUT = new Float64Array( 1 );
const SN_OUT = new Float64Array( 1 );
const R_DLARTGS = new Float64Array( 1 );


// MAIN //

/**
* Generates a plane rotation designed to introduce a bulge in implicit QR iteration for the bidiagonal SVD problem.
*
* ## Notes
*
* -   Computes `cs` and `sn` defining a plane rotation satisfying
*
*     ```text
*     [  cs  sn ]   [ x^2 - sigma ]   [ r ]
*     [ -sn  cs ] . [    x * y    ] = [ 0 ]    with r >= 0.
*     ```
*
* -   If `x^2 - sigma` and `x * y` are both zero, the rotation is by `PI/2`.
*
* @private
* @param {number} x - the `(1,1)` entry of an upper bidiagonal matrix
* @param {number} y - the `(1,2)` entry of an upper bidiagonal matrix
* @param {number} sigma - shift
* @param {Float64Array} cs - output (length-1 array): the cosine of the rotation
* @param {Float64Array} sn - output (length-1 array): the sine of the rotation
*/
function dlartgs( x, y, sigma, cs, sn ) {
	const csOut = CS_OUT;
	const snOut = SN_OUT;
	const r = R_DLARTGS;
	let s, w, z;

	// Compute the first column of `B^T * B - sigma^2 * I`, up to a scale factor.
	if (
		( sigma === 0.0 && Math.abs( x ) < THRESH ) ||
		( Math.abs( x ) === sigma && y === 0.0 )
	) {
		z = 0.0;
		w = 0.0;
	} else if ( sigma === 0.0 ) {
		if ( x >= 0.0 ) {
			z = x;
			w = y;
		} else {
			z = -x;
			w = -y;
		}
	} else if ( Math.abs( x ) < THRESH ) {
		z = -sigma * sigma;
		w = 0.0;
	} else {
		s = ( x >= 0.0 ) ? 1.0 : -1.0;
		z = s * ( Math.abs( x ) - sigma ) * ( s + ( sigma / x ) );
		w = s * y;
	}

	// Generate the rotation. The Fortran code calls `DLARTGP(W, Z, SN, CS, R)` with the argument order deliberately swapped: reordering ensures that if `z = 0` then the resulting rotation is by PI/2. In that Fortran call `DLARTGP(f=W, g=Z, cs=SN, sn=CS, r=R)`, dlartgp's cs slot receives the DLARTGS output `SN` and dlartgp's sn slot receives the DLARTGS output `CS`. Our dlartgp uses `out[0]=cs`, `out[1]=sn`, so `out[0]` (dlartgs cs) = `SCRATCH[1]` (dlartgp sn) and `out[1]` (dlartgs sn) = `SCRATCH[0]` (dlartgp cs).
	dlartgp( w, z, csOut, snOut, r );
	cs[ 0 ] = snOut[ 0 ];
	sn[ 0 ] = csOut[ 0 ];
}


// EXPORTS //

export default dlartgs;
