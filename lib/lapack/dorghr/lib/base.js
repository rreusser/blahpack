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

import dorgqr from '../../dorgqr/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `max(1,NH)*NB`, with `NB` the DORGQR block size.
*
* @private
* @param {integer} ilo - lower bound from DGEHRD (1-based)
* @param {integer} ihi - upper bound from DGEHRD (1-based)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( ilo, ihi ) {
	const nh = ihi - ilo;
	const nb = ilaenv( 1, 'DORGQR', ' ', nh, nh, nh, -1 );
	return Math.max( 1, nh ) * nb;
}


// MAIN //

/**
* Generates the real orthogonal matrix Q determined by DGEHRD when reducing a general matrix to Hessenberg form.
*
* Q = H(ilo) H(ilo+1) ... H(ihi-1)
*
* ## Notes
*
* -   ILO and IHI are 1-based, matching the Fortran convention.
* -   On entry, A must contain the reflector vectors as returned by DGEHRD.
* -   On exit, A contains the N-by-N orthogonal matrix Q.
* -   Q is the identity matrix except in the submatrix
*     Q(ilo:ihi-1, ilo:ihi-1) (0-based).
*
* @private
* @param {NonNegativeInteger} N - order of the matrix Q (N >= 0)
* @param {integer} ilo - lower bound from DGEHRD (0-based)
* @param {integer} ihi - upper bound from DGEHRD (0-based)
* @param {Float64Array} A - input/output matrix (N x N)
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} TAU - scalar factors of reflectors from DGEHRD (length N-1)
* @param {integer} strideTAU - stride for TAU
* @param {NonNegativeInteger} offsetTAU - starting index for TAU
* @param {Float64Array} WORK - workspace of length at least `max(1,ihi-ilo)`; for optimum performance it should hold `max(1,ihi-ilo)*NB` elements (`NB = 32`, the dorgqr block size), which enables the blocked path
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} status code (0 = success)
*/
function dorghr( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let i, j;

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	// Quick return if possible
	if ( N === 0 ) {
		return 0;
	}

	const sa1 = strideA1;
	const sa2 = strideA2;
	const oA = offsetA;
	const nh = ihi - ilo; // Number of reflectors (IHI and ILO are 1-based)

	// Shift the vectors which define the elementary reflectors one

	// Column to the right, and set the first ILO and the last N-IHI

	// Rows and columns to those of the unit matrix.

	// Fortran (1-based): DO 40 J = IHI, ILO+1, -1

	// In 0-based: j goes from ihi-1 down to ilo
	for ( j = ihi - 1; j >= ilo; j-- ) {
		// Zero rows 0..j-1 of column j
		// Fortran: DO 10 I = 1, J-1 => 0-based: i = 0..j-1
		for ( i = 0; i < j; i++ ) {
			A[ oA + ( i * sa1 ) + ( j * sa2 ) ] = 0.0;
		}
		// Copy reflector from column j-1 to column j for rows j+1..ihi-1
		// Fortran: DO 20 I = J+1, IHI => 0-based: i = j+1..ihi-1
		for ( i = j + 1; i < ihi; i++ ) {
			A[ oA + ( i * sa1 ) + ( j * sa2 ) ] = A[ oA + ( i * sa1 ) + ( ( j - 1 ) * sa2 ) ];
		}
		// Zero rows ihi..N-1 of column j
		// Fortran: DO 30 I = IHI+1, N => 0-based: i = ihi..N-1
		for ( i = ihi; i < N; i++ ) {
			A[ oA + ( i * sa1 ) + ( j * sa2 ) ] = 0.0;
		}
	}

	// Set columns 0..ilo-1 to identity columns
	// Fortran: DO 60 J = 1, ILO => 0-based: j = 0..ilo-1
	for ( j = 0; j < ilo; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ oA + ( i * sa1 ) + ( j * sa2 ) ] = 0.0;
		}
		A[ oA + ( j * sa1 ) + ( j * sa2 ) ] = 1.0;
	}

	// Set columns ihi..N-1 to identity columns
	// Fortran: DO 80 J = IHI+1, N => 0-based: j = ihi..N-1
	for ( j = ihi; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ oA + ( i * sa1 ) + ( j * sa2 ) ] = 0.0;
		}
		A[ oA + ( j * sa1 ) + ( j * sa2 ) ] = 1.0;
	}

	if ( nh > 0 ) {
		// Generate Q(ilo+1:ihi, ilo+1:ihi) (Fortran 1-based)
		// In 0-based: submatrix at (ilo, ilo) of size nh x nh
		// TAU starts at TAU[ilo-1] (0-based: the ilo-th element, which is
		// TAU(ILO) in Fortran)
		dorgqr(nh, nh, nh, A, sa1, sa2, oA + ( ilo * sa1 ) + ( ilo * sa2 ), TAU, strideTAU, offsetTAU + ( ( ilo - 1 ) * strideTAU ), WORK, strideWork, offsetWork);
	}

	return 0;
}


// EXPORTS //

export default dorghr;
export { computeOptimalWorkSize };
