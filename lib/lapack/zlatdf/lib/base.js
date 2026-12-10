/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret, hypot } from '../../../util.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import dzasum from '../../../blas/dzasum/lib/base.js';
import zgecon from '../../zgecon/lib/base.js';
import zgesc2 from '../../zgesc2/lib/base.js';
import zlassq from '../../zlassq/lib/base.js';
import zlaswp from '../../zlaswp/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// ZDOTC results: filled by zdotcAssign and read back right after the call
const DOT = new Float64Array( 2 );

// Scalar arguments, reused: set immediately before the call that reads them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

const ZERO = 0.0;
const ONE = 1.0;
const CDIV = new Float64Array( 2 );

const CONE = new Complex128( ONE, ZERO );
const MCONE = new Complex128( -ONE, -ZERO ); // the reference's -CONE is (-1, -0)

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const RCOND = new Float64Array( 1 );
const SCALE = new Float64Array( 1 );


// MAIN //

/**
* Uses the LU factorization of the n-by-n matrix Z computed by zgetc2
* and computes a contribution to the reciprocal Dif-estimate.
*
* The factorization of Z returned by zgetc2 has the form `Z = P*L*U*Q`,
* where P and Q are permutation matrices.
*
* When IJOB = 2, the routine uses the LU factorization and zgecon to
* estimate a lower bound on the reciprocal Dif.
*
* When IJOB != 2, a local look-ahead strategy is used to grow a
* solution vector that is large enough to make the reciprocal Dif small.
*
* IPIV and JPIV are 0-based pivot indices from zgetc2.
*
* @private
* @param {integer} ijob - method flag: 2 uses zgecon approximation; otherwise local look-ahead
* @param {NonNegativeInteger} N - order of the matrix Z
* @param {Complex128Array} Z - LU-factored N-by-N matrix from zgetc2
* @param {integer} strideZ1 - stride of the first dimension of `Z` (in complex elements)
* @param {integer} strideZ2 - stride of the second dimension of `Z` (in complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (in complex elements)
* @param {Complex128Array} RHS - right-hand side vector (overwritten with solution)
* @param {integer} strideRHS - stride for `RHS` (in complex elements)
* @param {NonNegativeInteger} offsetRHS - starting index for `RHS` (in complex elements)
* @param {Float64Array} rdsum - input/output (length-1 array): input sum of squares contribution
* @param {Float64Array} rdscal - input/output (length-1 array): input scaling factor
* @param {Int32Array} IPIV - row pivot indices from zgetc2, 0-based
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Int32Array} JPIV - column pivot indices from zgetc2, 0-based
* @param {integer} strideJPIV - stride for `JPIV`
* @param {NonNegativeInteger} offsetJPIV - starting index for `JPIV`
* @returns {Complex128Array} `RHS`
*/
function zlatdf( ijob, N, Z, strideZ1, strideZ2, offsetZ, RHS, strideRHS, offsetRHS, rdsum, rdscal, IPIV, strideIPIV, offsetIPIV, JPIV, strideJPIV, offsetJPIV ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let splus, sminu, dotR, bpR, bpI, bmR, bmI, pmR, pmI, wv;
	let tR, dR, dI, rR, rI, ix, i, j, k;


	const xp = new Complex128Array( N );
	const xm = new Complex128Array( N );
	const work = new Complex128Array( 4 * N );
	const rwork = new Float64Array( 2 * N );
	const rcond = RCOND;
	const scale = SCALE;

	const Zv = reinterpret( Z, 0 );
	const Rv = reinterpret( RHS, 0 );
	const sZ1 = strideZ1 * 2;
	const sZ2 = strideZ2 * 2;

	if ( ijob === 2 ) {
		// IJOB = 2: Compute approximate nullvector XM of Z

		// CALL ZGECON( 'I', N, Z, LDZ, ONE, RTEMP, WORK, RWORK, INFO )
		zgecon( 'inf-norm', N, Z, strideZ1, strideZ2, offsetZ, ONE, rcond, work, 1, 0, rwork, 1, 0 );

		// Copy WORK(N:2N-1) to XM
		zcopy( N, work, 1, N, xm, 1, 0 );

		// Apply inverse permutations IPIV to XM (reverse direction)

		// Fortran: CALL ZLASWP( 1, XM, LDZ, 1, N-1, IPIV, -1 )

		// For incx=-1, swap k1/k2 so k1 > k2 (JS convention)
		zlaswp( 1, xm, 1, 1, 0, N - 2, 0, -1, IPIV, -strideIPIV, offsetIPIV + ( ( N - 2 ) * strideIPIV ) );

		// TEMP = CONE / SQRT( ZDOTC(N, XM, 1, XM, 1) )
		zdotcAssign( N, xm, 1, 0, xm, 1, 0, DOT, 0 );
		rR = DOT[ 0 ];

		// ZDOTC(N, XM, 1, XM, 1) = sum conj(xm_i)*xm_i = sum |xm_i|^2,

		// Which is always real and non-negative. So sqrt is just real sqrt.
		dR = Math.sqrt( rR );

		// TEMP = CONE / SQRT(ZDOTC). Like the reference, this divides by zero (giving NaN) when every |XM(i)|^2 underflows, as for a Z with entries near 1e200.
		cmplx.divTo( CDIV, 0, ONE, ZERO, dR, ZERO );
		SCALAR.re = CDIV[ 0 ];
		SCALAR.im = CDIV[ 1 ];
		zscal( N, SCALAR, xm, 1, 0 );

		// Copy XM to XP
		zcopy( N, xm, 1, 0, xp, 1, 0 );

		// XP = XP + RHS
		zaxpy( N, CONE, RHS, strideRHS, offsetRHS, xp, 1, 0 );

		// RHS = RHS - XM
		zaxpy( N, MCONE, xm, 1, 0, RHS, strideRHS, offsetRHS );

		// CALL ZGESC2( N, Z, LDZ, RHS, IPIV, JPIV, SCALE )
		zgesc2( N, Z, strideZ1, strideZ2, offsetZ, RHS, strideRHS, offsetRHS, IPIV, strideIPIV, offsetIPIV, JPIV, strideJPIV, offsetJPIV, scale );

		// CALL ZGESC2( N, Z, LDZ, XP, IPIV, JPIV, SCALE )
		zgesc2( N, Z, strideZ1, strideZ2, offsetZ, xp, 1, 0, IPIV, strideIPIV, offsetIPIV, JPIV, strideJPIV, offsetJPIV, scale );

		// If |XP|_1 > |RHS|_1, copy XP to RHS
		if ( dzasum( N, xp, 1, 0 ) > dzasum( N, RHS, strideRHS, offsetRHS ) ) {
			zcopy( N, xp, 1, 0, RHS, strideRHS, offsetRHS );
		}

		// Compute the sum of squares
		scaleOut[ 0 ] = rdscal[ 0 ];
		sumsq[ 0 ] = rdsum[ 0 ];
		zlassq( N, RHS, strideRHS, offsetRHS, scaleOut, sumsq );
		rdscal[ 0 ] = scaleOut[ 0 ];
		rdsum[ 0 ] = sumsq[ 0 ];
	} else {
		// IJOB != 2: local look-ahead strategy

		// Apply permutations IPIV to RHS (forward: k1=0..N-2)
		// Fortran: CALL ZLASWP( 1, RHS, LDZ, 1, N-1, IPIV, 1 )
		// RHS is treated as a single-column matrix: strideA1=strideRHS, strideA2 irrelevant
		zlaswp( 1, RHS, strideRHS, strideRHS, offsetRHS, 0, N - 2, 1, IPIV, strideIPIV, offsetIPIV );

		// Solve for L-part choosing RHS either to +1 or -1.
		pmR = -ONE;
		pmI = -ZERO; // PMONE = -CONE is (-1, -0)

		for ( j = 0; j < N - 1; j++ ) {
			ix = ( offsetRHS + ( j * strideRHS ) ) * 2;

			// BP = RHS(J) + CONE
			bpR = Rv[ ix ] + ONE;
			bpI = Rv[ ix + 1 ] + 0.0; // CONE's +0 imaginary part turns a -0 into +0 (ticket 0152)

			// BM = RHS(J) - CONE
			bmR = Rv[ ix ] - ONE;
			bmI = Rv[ ix + 1 ];

			splus = ONE;

			// SPLUS = SPLUS + DBLE( ZDOTC( N-J-1, Z(J+1,J), 1, Z(J+1,J), 1 ) )
			zdotcAssign( N - j - 1, Z, strideZ1, offsetZ + ( ( j + 1 ) * strideZ1 ) + ( j * strideZ2 ), Z, strideZ1, offsetZ + ( ( j + 1 ) * strideZ1 ) + ( j * strideZ2 ), DOT, 0 );
			splus += DOT[ 0 ];

			// SMINU = DBLE( ZDOTC( N-J-1, Z(J+1,J), 1, RHS(J+1), 1 ) )
			zdotcAssign( N - j - 1, Z, strideZ1, offsetZ + ( ( j + 1 ) * strideZ1 ) + ( j * strideZ2 ), RHS, strideRHS, offsetRHS + ( ( j + 1 ) * strideRHS ), DOT, 0 );
			sminu = DOT[ 0 ];

			// SPLUS = SPLUS * DBLE( RHS(J) )
			splus *= Rv[ ix ];

			if ( splus > sminu ) {
				Rv[ ix ] = bpR;
				Rv[ ix + 1 ] = bpI;
			} else if ( sminu > splus ) {
				Rv[ ix ] = bmR;
				Rv[ ix + 1 ] = bmI;
			} else {
				// Updating sums are equal; choose PMONE, then flip
				Rv[ ix ] += pmR;
				Rv[ ix + 1 ] += pmI;
				pmR = ONE;
				pmI = ZERO;
			}

			// Compute the remaining r.h.s.: TEMP = -RHS(J)
			SCALAR.re = -Rv[ ix ];
			SCALAR.im = -Rv[ ix + 1 ];
			zaxpy( N - j - 1, SCALAR, Z, strideZ1, offsetZ + ( ( j + 1 ) * strideZ1 ) + ( j * strideZ2 ), RHS, strideRHS, offsetRHS + ( ( j + 1 ) * strideRHS ) );
		}

		// Solve for U-part, look-ahead for RHS(N-1) = +-1.
		// Copy RHS(0:N-2) to WORK(0:N-2), set WORK(N-1) = RHS(N-1) + 1, RHS(N-1) -= 1
		zcopy( N - 1, RHS, strideRHS, offsetRHS, work, 1, 0 );
		wv = reinterpret( work, 0 );

		ix = ( offsetRHS + ( ( N - 1 ) * strideRHS ) ) * 2;
		wv[ ( N - 1 ) * 2 ] = Rv[ ix ] + ONE;
		wv[ ( ( N - 1 ) * 2 ) + 1 ] = Rv[ ix + 1 ] + 0.0; // CONE's +0 imaginary part (ticket 0152)
		Rv[ ix ] -= ONE;

		splus = ZERO;
		sminu = ZERO;

		for ( i = N - 1; i >= 0; i-- ) {
			// TEMP = CONE / Z(I,I) - complex division
			ix = ( offsetZ * 2 ) + ( i * sZ1 ) + ( i * sZ2 );
			cmplx.divTo( CDIV, 0, ONE, ZERO, Zv[ ix ], Zv[ ix + 1 ] );
			tR = CDIV[ 0 ];
			rR = CDIV[ 1 ];

			// WORK(I) = WORK(I) * TEMP
			rI = wv[ i * 2 ];
			dR = wv[ ( i * 2 ) + 1 ];
			wv[ i * 2 ] = ( rI * tR ) - ( dR * rR );
			wv[ ( i * 2 ) + 1 ] = ( rI * rR ) + ( dR * tR );

			// RHS(I) = RHS(I) * TEMP
			ix = ( offsetRHS + ( i * strideRHS ) ) * 2;
			rI = Rv[ ix ];
			dR = Rv[ ix + 1 ];
			Rv[ ix ] = ( rI * tR ) - ( dR * rR );
			Rv[ ix + 1 ] = ( rI * rR ) + ( dR * tR );

			for ( k = i + 1; k < N; k++ ) {
				// Z(I,K) * TEMP
				dotR = ( offsetZ * 2 ) + ( i * sZ1 ) + ( k * sZ2 );
				dR = ( Zv[ dotR ] * tR ) - ( Zv[ dotR + 1 ] * rR );
				dI = ( Zv[ dotR ] * rR ) + ( Zv[ dotR + 1 ] * tR );

				// WORK(I) = WORK(I) - WORK(K) * (Z(I,K)*TEMP)
				wv[ i * 2 ] -= ( wv[ k * 2 ] * dR ) - ( wv[ ( k * 2 ) + 1 ] * dI );
				wv[ ( i * 2 ) + 1 ] -= ( wv[ k * 2 ] * dI ) + ( wv[ ( k * 2 ) + 1 ] * dR );

				// RHS(I) = RHS(I) - RHS(K) * (Z(I,K)*TEMP)
				ix = ( offsetRHS + ( i * strideRHS ) ) * 2;
				rI = ( offsetRHS + ( k * strideRHS ) ) * 2;
				Rv[ ix ] -= ( Rv[ rI ] * dR ) - ( Rv[ rI + 1 ] * dI );
				Rv[ ix + 1 ] -= ( Rv[ rI ] * dI ) + ( Rv[ rI + 1 ] * dR );
			}

			// SPLUS = SPLUS + ABS( WORK(I) ) - complex absolute value
			splus += hypot( wv[ i * 2 ], wv[ ( i * 2 ) + 1 ] );

			// SMINU = SMINU + ABS( RHS(I) ) - complex absolute value
			ix = ( offsetRHS + ( i * strideRHS ) ) * 2;
			sminu += hypot( Rv[ ix ], Rv[ ix + 1 ] );
		}

		if ( splus > sminu ) {
			// Copy WORK to RHS
			zcopy( N, work, 1, 0, RHS, strideRHS, offsetRHS );
		}

		// Apply the permutations JPIV to the computed solution (RHS) in reverse
		// Fortran: CALL ZLASWP( 1, RHS, LDZ, 1, N-1, JPIV, -1 )
		// For incx=-1, swap k1/k2 so k1 > k2 (JS convention)
		zlaswp( 1, RHS, strideRHS, strideRHS, offsetRHS, N - 2, 0, -1, JPIV, -strideJPIV, offsetJPIV + ( ( N - 2 ) * strideJPIV ) );

		// Compute the sum of squares
		scaleOut[ 0 ] = rdscal[ 0 ];
		sumsq[ 0 ] = rdsum[ 0 ];
		zlassq( N, RHS, strideRHS, offsetRHS, scaleOut, sumsq );
		rdscal[ 0 ] = scaleOut[ 0 ];
		rdsum[ 0 ] = sumsq[ 0 ];
	}

	return RHS;
}


// EXPORTS //

export default zlatdf;
