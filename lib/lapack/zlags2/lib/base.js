/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import dlasv2 from '../../dlasv2/lib/base.js';
import zlartg from '../../zlartg/lib/base.js';
import { real, imag, reinterpret, hypot } from '../../../util.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

// Workspace arrays for zlartg calls:
const lartgF = new Complex128Array( 1 );
const lartgG = new Complex128Array( 1 );
const lartgC = new Float64Array( 1 );
const lartgS = new Complex128Array( 1 );
const lartgR = new Complex128Array( 1 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SSMIN = new Float64Array( 1 );
const SSMAX = new Float64Array( 1 );
const SNR_OUT = new Float64Array( 1 );
const CSR_OUT = new Float64Array( 1 );
const SNL_OUT = new Float64Array( 1 );
const CSL_OUT = new Float64Array( 1 );


// FUNCTIONS //

/**
* Computes `ABS1(z) = |Re(z)| + |Im(z)|` (Fortran CABS1 statement function).
*
* @private
* @param {number} zr - real part
* @param {number} zi - imaginary part
* @returns {number} 1-norm of the complex number
*/
function abs1( zr, zi ) {
	return Math.abs( zr ) + Math.abs( zi );
}

/**
* Sets a Complex128Array element from real and imaginary parts.
*
* @private
* @param {Complex128Array} arr - target array
* @param {number} re - real part
* @param {number} im - imaginary part
*/
function setComplex( arr, re, im ) {
	const v = new Float64Array( arr.buffer );
	v[ 0 ] = re;
	v[ 1 ] = im;
}

/**
* Calls zlartg and returns { csq, snqR, snqI }.
*
* @private
* @param {number} fr - real part of f
* @param {number} fi - imaginary part of f
* @param {number} gr - real part of g
* @param {number} gi - imaginary part of g
* @returns {{csq: number, snqR: number, snqI: number}} object with `csq`, `snqR`, `snqI`
*/
function callZlartg( fr, fi, gr, gi ) {

	setComplex( lartgF, fr, fi );
	setComplex( lartgG, gr, gi );
	zlartg( lartgF, 0, lartgG, 0, lartgC, 0, lartgS, 0, lartgR, 0 );

	const sv = new Float64Array( lartgS.buffer );
	return {
		'csq': lartgC[ 0 ],
		'snqR': sv[ 0 ],
		'snqI': sv[ 1 ]
	};
}


// MAIN //

/**
* Computes 2-by-2 unitary matrices U, V and Q, such that if ( UPPER ) then Uᴴ·A·Q = Uᴴ·( A1 A2 )·Q = ( x 0 ) ( 0 A3 ) ( x x ) and Vᴴ·B·Q = Vᴴ·( B1 B2 )·Q = ( x 0 ) ( 0 B3 ) ( x x ) or if ( .NOT.UPPER ) then Uᴴ·A·Q = Uᴴ·( A1 0 )·Q = ( x x ) ( A2 A3 ) ( 0 x ) and Vᴴ·B·Q = Vᴴ·( B1 0 )·Q = ( x x ) ( B2 B3 ) ( 0 x ).
*
* ```text
*   U**H * A * Q = U**H * ( A1 A2 ) * Q = ( x  0  )
*                         ( 0  A3 )       ( x  x  )
* ```
*
* and
*
* ```text
*   V**H * B * Q = V**H * ( B1 B2 ) * Q = ( x  0  )
*                         ( 0  B3 )       ( x  x  )
* ```
*
* or if UPPER is false:
*
* ```text
*   U**H * A * Q = U**H * ( A1 0  ) * Q = ( x  x  )
*                         ( A2 A3 )       ( 0  x  )
* ```
*
* and
*
* ```text
*   V**H * B * Q = V**H * ( B1 0  ) * Q = ( x  x  )
*                         ( B2 B3 )       ( 0  x  )
* ```
*
* where A1, A3, B1, B3 are real and A2, B2 are complex.
*
* @private
* @param {boolean} upper - whether the input matrices are upper triangular
* @param {number} a1 - (1,1) element of A (real)
* @param {Complex128} a2 - off-diagonal element of A (complex)
* @param {number} a3 - (2,2) element of A (real)
* @param {number} b1 - (1,1) element of B (real)
* @param {Complex128} b2 - off-diagonal element of B (complex)
* @param {number} b3 - (2,2) element of B (real)
* @param {Float64Array} csu - output (length-1 array): `csu`
* @param {Complex128Array} snu - output (length-1 array): the desired unitary matrix U
* @param {NonNegativeInteger} offsetSnu - starting index for `snu` (in complex elements)
* @param {Float64Array} csv - output (length-1 array): `csv`
* @param {Complex128Array} snv - output (length-1 array): the desired unitary matrix V
* @param {NonNegativeInteger} offsetSnv - starting index for `snv` (in complex elements)
* @param {Float64Array} csq - output (length-1 array): `csq`
* @param {Complex128Array} snq - output (length-1 array): the desired unitary matrix Q
* @param {NonNegativeInteger} offsetSnq - starting index for `snq` (in complex elements)
*/
function zlags2( upper, a1, a2, a3, b1, b2, b3, csu, snu, offsetSnu, csv, snv, offsetSnv, csq, snq, offsetSnq ) {
	const snuv = reinterpret( snu, 0 );
	const snvv = reinterpret( snv, 0 );
	const snqv = reinterpret( snq, 0 );
	const ssmin = SSMIN;
	ssmin[ 0 ] = 0.0;
	const ssmax = SSMAX;
	ssmax[ 0 ] = 0.0;
	const snrOut = SNR_OUT;
	const csrOut = CSR_OUT;
	const snlOut = SNL_OUT;
	const cslOut = CSL_OUT;
	let ua11R2, ua22R2, vb11R2, vb22R2, ua22R, ua11R, vb22R, vb11R, aua11;
	let aua12, aua21, aua22, avb11, avb12, avb21, avb22, ua11I, ua12R, ua12I;
	let ua21R, ua21I, ua22I, vb11I, vb12R, vb12I, vb21R, vb21I, vb22I, snuR;
	let snuI, snvR, snvI, snqR, snqI, d1R, d1I, csl, csr, snl;
	let snr, out, bR, bI, cR, cI, fb, fc, a, d, tR, tI, pR, pI;

	const a2R = real( a2 );
	const a2I = imag( a2 );
	const b2R = real( b2 );
	const b2I = imag( b2 );

	if ( upper ) {
		// Input matrices A and B are upper triangular matrices.
		// Form matrix C = A*adj(B) = ( a b )
		//                             ( 0 d )
		a = a1 * b3;
		d = a3 * b1;

		// B = A2*B1 - A1*B2 (complex*real - real*complex)
		bR = mixed.rmulRe( b1, a2R, a2I ) - mixed.rmulRe( a1, b2R, b2I );
		bI = mixed.rmulIm( b1, a2R, a2I ) - mixed.rmulIm( a1, b2R, b2I );
		fb = hypot( bR, bI );

		// Transform complex 2-by-2 matrix C to real matrix by unitary

		// Diagonal matrix diag(1, D1).
		d1R = ONE;
		d1I = ZERO;
		if ( fb !== ZERO ) {
			// D1 = B / |B|:
			d1R = mixed.rdivRe( bR, bI, fb );
			d1I = mixed.rdivIm( bR, bI, fb );
		}

		// The SVD of real 2 by 2 triangular C
		dlasv2( a, fb, d, ssmin, ssmax, snrOut, csrOut, snlOut, cslOut );
		snr = snrOut[ 0 ];
		csr = csrOut[ 0 ];
		snl = snlOut[ 0 ];
		csl = cslOut[ 0 ];

		if ( Math.abs( csl ) >= Math.abs( snl ) || Math.abs( csr ) >= Math.abs( snr ) ) {
			// Compute the (1,1) and (1,2) elements of U**H *A and V**H *B,
			// And (1,2) element of |U|**H *|A| and |V|**H *|B|.
			ua11R = csl * a1;

			// UA12 = CSL*A2 + D1*SNL*A3 (real*complex + ( complex*real )*real)
			tR = mixed.rmulRe( snl, d1R, d1I );
			tI = mixed.rmulIm( snl, d1R, d1I );
			ua12R = mixed.rmulRe( csl, a2R, a2I ) + mixed.rmulRe( a3, tR, tI );
			ua12I = mixed.rmulIm( csl, a2R, a2I ) + mixed.rmulIm( a3, tR, tI );

			vb11R = csr * b1;

			// VB12 = CSR*B2 + D1*SNR*B3 (real*complex + ( complex*real )*real)
			tR = mixed.rmulRe( snr, d1R, d1I );
			tI = mixed.rmulIm( snr, d1R, d1I );
			vb12R = mixed.rmulRe( csr, b2R, b2I ) + mixed.rmulRe( b3, tR, tI );
			vb12I = mixed.rmulIm( csr, b2R, b2I ) + mixed.rmulIm( b3, tR, tI );

			aua12 = ( Math.abs( csl ) * abs1( a2R, a2I ) ) + ( Math.abs( snl ) * Math.abs( a3 ) );
			avb12 = ( Math.abs( csr ) * abs1( b2R, b2I ) ) + ( Math.abs( snr ) * Math.abs( b3 ) );

			// Zero (1,2) elements of U**H *A and V**H *B
			if ( ( Math.abs( ua11R ) + abs1( ua12R, ua12I ) ) === ZERO ) {
				// ZLARTG( -DCMPLX(VB11R), DCONJG(VB12), CSQ, SNQ, R )
				out = callZlartg( -vb11R, ZERO, vb12R, -vb12I );
			} else if ( ( Math.abs( vb11R ) + abs1( vb12R, vb12I ) ) === ZERO ) {
				// ZLARTG( -DCMPLX(UA11R), DCONJG(UA12), CSQ, SNQ, R )
				out = callZlartg( -ua11R, ZERO, ua12R, -ua12I );
			} else if ( aua12 / ( Math.abs( ua11R ) + abs1( ua12R, ua12I ) ) <= avb12 / ( Math.abs( vb11R ) + abs1( vb12R, vb12I ) ) ) {
				out = callZlartg( -ua11R, ZERO, ua12R, -ua12I );
			} else {
				out = callZlartg( -vb11R, ZERO, vb12R, -vb12I );
			}
			csq[ 0 ] = out.csq;
			snqR = out.snqR;
			snqI = out.snqI;

			csu[ 0 ] = csl;

			// SNU = -( D1*SNL ) (complex * real)
			snuR = -mixed.rmulRe( snl, d1R, d1I );
			snuI = -mixed.rmulIm( snl, d1R, d1I );
			csv[ 0 ] = csr;

			// SNV = -( D1*SNR ) (complex * real)
			snvR = -mixed.rmulRe( snr, d1R, d1I );
			snvI = -mixed.rmulIm( snr, d1R, d1I );
		} else {
			// Compute the (2,1) and (2,2) elements of U**H *A and V**H *B,
			// And (2,2) element of |U|**H *|A| and |V|**H *|B|.

			// UA21 = -( ( DCONJG(D1)*SNL )*A1 ): Fortran's unary minus applies to the whole product
			tR = mixed.rmulRe( snl, d1R, -d1I );
			tI = mixed.rmulIm( snl, d1R, -d1I );
			ua21R = -mixed.rmulRe( a1, tR, tI );
			ua21I = -mixed.rmulIm( a1, tR, tI );

			// UA22 = -( ( DCONJG(D1)*SNL )*A2 ) + CSL*A3: a complex product, then complex plus real
			pR = ( tR * a2R ) - ( tI * a2I );
			pI = ( tR * a2I ) + ( tI * a2R );
			ua22R2 = -pR + ( csl * a3 );
			ua22I = -pI + 0.0;

			// VB21 = -( ( DCONJG(D1)*SNR )*B1 )
			tR = mixed.rmulRe( snr, d1R, -d1I );
			tI = mixed.rmulIm( snr, d1R, -d1I );
			vb21R = -mixed.rmulRe( b1, tR, tI );
			vb21I = -mixed.rmulIm( b1, tR, tI );

			// VB22 = -( ( DCONJG(D1)*SNR )*B2 ) + CSR*B3
			pR = ( tR * b2R ) - ( tI * b2I );
			pI = ( tR * b2I ) + ( tI * b2R );
			vb22R2 = -pR + ( csr * b3 );
			vb22I = -pI + 0.0;

			aua22 = ( Math.abs( snl ) * abs1( a2R, a2I ) ) + ( Math.abs( csl ) * Math.abs( a3 ) );
			avb22 = ( Math.abs( snr ) * abs1( b2R, b2I ) ) + ( Math.abs( csr ) * Math.abs( b3 ) );

			// Zero (2,2) elements of U**H *A and V**H *B, and then swap.
			if ( ( abs1( ua21R, ua21I ) + abs1( ua22R2, ua22I ) ) === ZERO ) {
				// ZLARTG( -DCONJG(VB21), DCONJG(VB22), CSQ, SNQ, R )
				out = callZlartg( -vb21R, vb21I, vb22R2, -vb22I );
			} else if ( ( abs1( vb21R, vb21I ) + abs1( vb22R2, vb22I ) ) === ZERO ) {
				out = callZlartg( -ua21R, ua21I, ua22R2, -ua22I );
			} else if ( aua22 / ( abs1( ua21R, ua21I ) + abs1( ua22R2, ua22I ) ) <= avb22 / ( abs1( vb21R, vb21I ) + abs1( vb22R2, vb22I ) ) ) {
				out = callZlartg( -ua21R, ua21I, ua22R2, -ua22I );
			} else {
				out = callZlartg( -vb21R, vb21I, vb22R2, -vb22I );
			}
			csq[ 0 ] = out.csq;
			snqR = out.snqR;
			snqI = out.snqI;

			csu[ 0 ] = snl;

			// SNU = D1*CSL (complex * real)
			snuR = mixed.rmulRe( csl, d1R, d1I );
			snuI = mixed.rmulIm( csl, d1R, d1I );
			csv[ 0 ] = snr;

			// SNV = D1*CSR (complex * real)
			snvR = mixed.rmulRe( csr, d1R, d1I );
			snvI = mixed.rmulIm( csr, d1R, d1I );
		}
	} else {
		// Input matrices A and B are lower triangular matrices.
		// Form matrix C = A*adj(B) = ( a 0 )
		//                             ( c d )
		a = a1 * b3;
		d = a3 * b1;

		// C = A2*B3 - A3*B2 (complex*real - real*complex)
		cR = mixed.rmulRe( b3, a2R, a2I ) - mixed.rmulRe( a3, b2R, b2I );
		cI = mixed.rmulIm( b3, a2R, a2I ) - mixed.rmulIm( a3, b2R, b2I );
		fc = hypot( cR, cI );

		// Transform complex 2-by-2 matrix C to real matrix by unitary

		// Diagonal matrix diag(D1, 1).
		d1R = ONE;
		d1I = ZERO;
		if ( fc !== ZERO ) {
			// D1 = C / |C|:
			d1R = mixed.rdivRe( cR, cI, fc );
			d1I = mixed.rdivIm( cR, cI, fc );
		}

		// The SVD of real 2 by 2 triangular C
		dlasv2( a, fc, d, ssmin, ssmax, snrOut, csrOut, snlOut, cslOut );
		snr = snrOut[ 0 ];
		csr = csrOut[ 0 ];
		snl = snlOut[ 0 ];
		csl = cslOut[ 0 ];

		if ( Math.abs( csr ) >= Math.abs( snr ) || Math.abs( csl ) >= Math.abs( snl ) ) {
			// Compute the (2,1) and (2,2) elements of U**H *A and V**H *B,
			// And (2,1) element of |U|**H *|A| and |V|**H *|B|.

			// UA21 = -( ( D1*SNR )*A1 ) + CSR*A2 (-( complex*real )*real + real*complex)
			tR = mixed.rmulRe( snr, d1R, d1I );
			tI = mixed.rmulIm( snr, d1R, d1I );
			ua21R = -mixed.rmulRe( a1, tR, tI ) + mixed.rmulRe( csr, a2R, a2I );
			ua21I = -mixed.rmulIm( a1, tR, tI ) + mixed.rmulIm( csr, a2R, a2I );
			ua22R = csr * a3;

			// VB21 = -( ( D1*SNL )*B1 ) + CSL*B2
			tR = mixed.rmulRe( snl, d1R, d1I );
			tI = mixed.rmulIm( snl, d1R, d1I );
			vb21R = -mixed.rmulRe( b1, tR, tI ) + mixed.rmulRe( csl, b2R, b2I );
			vb21I = -mixed.rmulIm( b1, tR, tI ) + mixed.rmulIm( csl, b2R, b2I );
			vb22R = csl * b3;

			aua21 = ( Math.abs( snr ) * Math.abs( a1 ) ) + ( Math.abs( csr ) * abs1( a2R, a2I ) );
			avb21 = ( Math.abs( snl ) * Math.abs( b1 ) ) + ( Math.abs( csl ) * abs1( b2R, b2I ) );

			// Zero (2,1) elements of U**H *A and V**H *B.
			if ( ( abs1( ua21R, ua21I ) + Math.abs( ua22R ) ) === ZERO ) {
				// ZLARTG( DCMPLX(VB22R), VB21, CSQ, SNQ, R )
				out = callZlartg( vb22R, ZERO, vb21R, vb21I );
			} else if ( ( abs1( vb21R, vb21I ) + Math.abs( vb22R ) ) === ZERO ) {
				out = callZlartg( ua22R, ZERO, ua21R, ua21I );
			} else if ( aua21 / ( abs1( ua21R, ua21I ) + Math.abs( ua22R ) ) <= avb21 / ( abs1( vb21R, vb21I ) + Math.abs( vb22R ) ) ) {
				out = callZlartg( ua22R, ZERO, ua21R, ua21I );
			} else {
				out = callZlartg( vb22R, ZERO, vb21R, vb21I );
			}
			csq[ 0 ] = out.csq;
			snqR = out.snqR;
			snqI = out.snqI;

			csu[ 0 ] = csr;

			// SNU = -( DCONJG(D1)*SNR ) (complex * real)
			snuR = -mixed.rmulRe( snr, d1R, -d1I );
			snuI = -mixed.rmulIm( snr, d1R, -d1I );
			csv[ 0 ] = csl;

			// SNV = -( DCONJG(D1)*SNL )
			snvR = -mixed.rmulRe( snl, d1R, -d1I );
			snvI = -mixed.rmulIm( snl, d1R, -d1I );
		} else {
			// Compute the (1,1) and (1,2) elements of U**H *A and V**H *B,
			// And (1,1) element of |U|**H *|A| and |V|**H *|B|.

			// UA11 = CSR*A1 + ( DCONJG(D1)*SNR )*A2: real plus a complex product
			tR = mixed.rmulRe( snr, d1R, -d1I );
			tI = mixed.rmulIm( snr, d1R, -d1I );
			pR = ( tR * a2R ) - ( tI * a2I );
			pI = ( tR * a2I ) + ( tI * a2R );
			ua11R2 = ( csr * a1 ) + pR;
			ua11I = 0.0 + pI;

			// UA12 = ( DCONJG(D1)*SNR )*A3 (complex * real * real)
			ua12R = mixed.rmulRe( a3, tR, tI );
			ua12I = mixed.rmulIm( a3, tR, tI );

			// VB11 = CSL*B1 + ( DCONJG(D1)*SNL )*B2
			tR = mixed.rmulRe( snl, d1R, -d1I );
			tI = mixed.rmulIm( snl, d1R, -d1I );
			pR = ( tR * b2R ) - ( tI * b2I );
			pI = ( tR * b2I ) + ( tI * b2R );
			vb11R2 = ( csl * b1 ) + pR;
			vb11I = 0.0 + pI;

			// VB12 = ( DCONJG(D1)*SNL )*B3
			vb12R = mixed.rmulRe( b3, tR, tI );
			vb12I = mixed.rmulIm( b3, tR, tI );

			aua11 = ( Math.abs( csr ) * Math.abs( a1 ) ) + ( Math.abs( snr ) * abs1( a2R, a2I ) );
			avb11 = ( Math.abs( csl ) * Math.abs( b1 ) ) + ( Math.abs( snl ) * abs1( b2R, b2I ) );

			// Zero (1,1) elements of U**H *A and V**H *B, and then swap.
			if ( ( abs1( ua11R2, ua11I ) + abs1( ua12R, ua12I ) ) === ZERO ) {
				out = callZlartg( vb12R, vb12I, vb11R2, vb11I );
			} else if ( ( abs1( vb11R2, vb11I ) + abs1( vb12R, vb12I ) ) === ZERO ) {
				out = callZlartg( ua12R, ua12I, ua11R2, ua11I );
			} else if ( aua11 / ( abs1( ua11R2, ua11I ) + abs1( ua12R, ua12I ) ) <= avb11 / ( abs1( vb11R2, vb11I ) + abs1( vb12R, vb12I ) ) ) {
				out = callZlartg( ua12R, ua12I, ua11R2, ua11I );
			} else {
				out = callZlartg( vb12R, vb12I, vb11R2, vb11I );
			}
			csq[ 0 ] = out.csq;
			snqR = out.snqR;
			snqI = out.snqI;

			csu[ 0 ] = snr;

			// SNU = DCONJG(D1)*CSR (complex * real)
			snuR = mixed.rmulRe( csr, d1R, -d1I );
			snuI = mixed.rmulIm( csr, d1R, -d1I );
			csv[ 0 ] = snl;

			// SNV = DCONJG(D1)*CSL
			snvR = mixed.rmulRe( csl, d1R, -d1I );
			snvI = mixed.rmulIm( csl, d1R, -d1I );
		}
	}

	snuv[ offsetSnu * 2 ] = snuR;
	snuv[ ( offsetSnu * 2 ) + 1 ] = snuI;
	snvv[ offsetSnv * 2 ] = snvR;
	snvv[ ( offsetSnv * 2 ) + 1 ] = snvI;
	snqv[ offsetSnq * 2 ] = snqR;
	snqv[ ( offsetSnq * 2 ) + 1 ] = snqI;
}


// EXPORTS //

export default zlags2;
