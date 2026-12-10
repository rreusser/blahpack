/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth, max-lines-per-function, no-mixed-operators */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zgttrs from '../../zgttrs/lib/base.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import zlagtm from '../../zlagtm/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ITMAX = 5;
const EPS = dlamch( 'epsilon' );
const SAFMIN = dlamch( 'safe-minimum' );
const CONE = new Complex128( 1.0, 0.0 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KASE_ZGTRFS = new Int32Array( 1 );
const EST_ZGTRFS = new Float64Array( 1 );
const ISAVE_ZGTRFS = new Int32Array( 3 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {Float64Array} v - Float64 view of complex array
* @param {integer} idx - index of real part in Float64 view
* @returns {number} CABS1 value
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Improves the computed solution to a complex tridiagonal system and provides error bounds.
*
* ## Notes
*
* -   Uses the LU factorization computed by zgttrf.
* -   IPIV must contain 0-based pivot indices (as produced by zgttrf).
* -   `trans`: `no-transpose` (A\*X=B), `transpose` (A^T\*X=B), or `conjugate-transpose` (A^H\*X=B).
* -   When NOTRAN, the forward error bound estimation uses `conjugate-transpose` (A^H), not `transpose`, as required for complex matrices.
*
* @private
* @param {TransposeOperation} trans - specifies the form of the system
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} nrhs - number of right-hand side columns
* @param {Complex128Array} DL - sub-diagonal of original A (length N-1)
* @param {integer} strideDL - stride for DL (complex elements)
* @param {NonNegativeInteger} offsetDL - offset for DL (complex elements)
* @param {Complex128Array} d - diagonal of original A (length N)
* @param {integer} strideD - stride for d (complex elements)
* @param {NonNegativeInteger} offsetD - offset for d (complex elements)
* @param {Complex128Array} DU - super-diagonal of original A (length N-1)
* @param {integer} strideDU - stride for DU (complex elements)
* @param {NonNegativeInteger} offsetDU - offset for DU (complex elements)
* @param {Complex128Array} DLF - factored sub-diagonal from zgttrf (length N-1)
* @param {integer} strideDLF - stride for DLF (complex elements)
* @param {NonNegativeInteger} offsetDLF - offset for DLF (complex elements)
* @param {Complex128Array} DF - factored diagonal from zgttrf (length N)
* @param {integer} strideDF - stride for DF (complex elements)
* @param {NonNegativeInteger} offsetDF - offset for DF (complex elements)
* @param {Complex128Array} DUF - factored super-diagonal from zgttrf (length N-1)
* @param {integer} strideDUF - stride for DUF (complex elements)
* @param {NonNegativeInteger} offsetDUF - offset for DUF (complex elements)
* @param {Complex128Array} DU2 - second superdiagonal from zgttrf (length N-2)
* @param {integer} strideDU2 - stride for DU2 (complex elements)
* @param {NonNegativeInteger} offsetDU2 - offset for DU2 (complex elements)
* @param {Int32Array} IPIV - pivot indices from zgttrf (0-based)
* @param {integer} strideIPIV - stride for IPIV
* @param {NonNegativeInteger} offsetIPIV - offset for IPIV
* @param {Complex128Array} B - right-hand side matrix (N x NRHS)
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - offset for B (complex elements)
* @param {Complex128Array} X - solution matrix (N x NRHS), refined on output
* @param {integer} strideX1 - stride of the first dimension of X (complex elements)
* @param {integer} strideX2 - stride of the second dimension of X (complex elements)
* @param {NonNegativeInteger} offsetX - offset for X (complex elements)
* @param {Float64Array} FERR - output forward error bounds (length nrhs)
* @param {integer} strideFERR - stride for FERR
* @param {NonNegativeInteger} offsetFERR - offset for FERR
* @param {Float64Array} BERR - output backward error bounds (length nrhs)
* @param {integer} strideBERR - stride for BERR
* @param {NonNegativeInteger} offsetBERR - offset for BERR
* @param {Complex128Array} WORK - workspace of length >= 2*N complex elements
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - offset for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace of length >= N
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - offset for RWORK
* @returns {integer} info - 0 if successful
*/
function zgtrfs( trans, N, nrhs, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU, DLF, strideDLF, offsetDLF, DF, strideDF, offsetDF, DUF, strideDUF, offsetDUF, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, B, strideB1, strideB2, offsetB, X, strideX1, strideX2, offsetX, FERR, strideFERR, offsetFERR, BERR, strideBERR, offsetBERR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let lstres, mp, rwk, wre, wim, count, s, i, j;
	/** @type {TransposeOperation} */
	let transn;
	/** @type {TransposeOperation} */
	let transt;

	// Quick return if possible
	if ( N === 0 || nrhs === 0 ) {
		for ( j = 0; j < nrhs; j++ ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] = 0.0;
			BERR[ offsetBERR + ( j * strideBERR ) ] = 0.0;
		}
		return 0;
	}

	const notran = ( trans === 'no-transpose' );
	if ( notran ) {
		transn = 'no-transpose';
		transt = 'conjugate-transpose';
	} else {
		transn = 'conjugate-transpose';
		transt = 'no-transpose';
	}

	// NZ = maximum number of nonzero entries in each row of A, plus 1
	const nz = 4;
	const safe1 = nz * SAFMIN;
	const safe2 = safe1 / EPS;

	// Get Float64 views for element access
	const WORKv = reinterpret( WORK, 0 );
	const Bv = reinterpret( B, 0 );
	const Xv = reinterpret( X, 0 );
	const DLv = reinterpret( DL, 0 );
	const DUv = reinterpret( DU, 0 );
	const dv = reinterpret( d, 0 );

	// Convert complex-element strides to Float64 strides
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sx1 = strideX1 * 2;
	const sx2 = strideX2 * 2;
	const sw = strideWork * 2;
	const sdl = strideDL * 2;
	const sdu = strideDU * 2;
	const sd = strideD * 2;
	const oB = offsetB * 2;
	const oX = offsetX * 2;
	const oW = offsetWork * 2;
	const oDL = offsetDL * 2;
	const oDU = offsetDU * 2;
	const oD = offsetD * 2;

	// Allocate state arrays for zlacn2
	const KASE = KASE_ZGTRFS;
	const EST = EST_ZGTRFS;
	const ISAVE = ISAVE_ZGTRFS;
	ISAVE.fill( 0 );

	// Do for each right-hand side
	for ( j = 0; j < nrhs; j++ ) {
		count = 1;
		lstres = 3.0;

		// Iterative refinement loop
		while ( true ) {
			// Compute residual R = B(:,j) - op(A) * X(:,j)
			// Copy B(:,j) into WORK(0:N-1)
			zcopy( N, B, strideB1, offsetB + ( j * strideB2 ), WORK, strideWork, offsetWork );

			// WORK(0:N-1) += -1 * op(A) * X(:,j)
			zlagtm( trans, N, 1, -1.0, DL, strideDL, offsetDL, d, strideD, offsetD, DU, strideDU, offsetDU, X, strideX1, strideX2, offsetX + ( j * strideX2 ), 1.0, WORK, strideWork, N * strideWork, offsetWork );

			// Compute componentwise relative backward error

			// RWORK(0:N-1) = |B(:,j)| + |op(A)| * |X(:,j)|  (using CABS1)
			if ( notran ) {
				if ( N === 1 ) {
					RWORK[ offsetRWork ] = cabs1( Bv, oB + ( j * sb2 ) ) + cabs1( dv, oD ) * cabs1( Xv, oX + ( j * sx2 ) );
				} else {
					RWORK[ offsetRWork ] = cabs1( Bv, oB + ( j * sb2 ) ) + cabs1( dv, oD ) * cabs1( Xv, oX + ( j * sx2 ) ) + cabs1( DUv, oDU ) * cabs1( Xv, oX + sx1 + ( j * sx2 ) );
					for ( i = 1; i < N - 1; i++ ) {
						RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( Bv, oB + ( i * sb1 ) + ( j * sb2 ) ) + cabs1( DLv, oDL + ( ( i - 1 ) * sdl ) ) * cabs1( Xv, oX + ( ( i - 1 ) * sx1 ) + ( j * sx2 ) ) + cabs1( dv, oD + ( i * sd ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) ) + cabs1( DUv, oDU + ( i * sdu ) ) * cabs1( Xv, oX + ( ( i + 1 ) * sx1 ) + ( j * sx2 ) );
					}
					RWORK[ offsetRWork + ( ( N - 1 ) * strideRWork ) ] = cabs1( Bv, oB + ( ( N - 1 ) * sb1 ) + ( j * sb2 ) ) + cabs1( DLv, oDL + ( ( N - 2 ) * sdl ) ) * cabs1( Xv, oX + ( ( N - 2 ) * sx1 ) + ( j * sx2 ) ) + cabs1( dv, oD + ( ( N - 1 ) * sd ) ) * cabs1( Xv, oX + ( ( N - 1 ) * sx1 ) + ( j * sx2 ) );
				}
			} else if ( N === 1 ) {
				RWORK[ offsetRWork ] = cabs1( Bv, oB + ( j * sb2 ) ) + cabs1( dv, oD ) * cabs1( Xv, oX + ( j * sx2 ) );
			} else {
				RWORK[ offsetRWork ] = cabs1( Bv, oB + ( j * sb2 ) ) + cabs1( dv, oD ) * cabs1( Xv, oX + ( j * sx2 ) ) + cabs1( DLv, oDL ) * cabs1( Xv, oX + sx1 + ( j * sx2 ) );
				for ( i = 1; i < N - 1; i++ ) {
					RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( Bv, oB + ( i * sb1 ) + ( j * sb2 ) ) + cabs1( DUv, oDU + ( ( i - 1 ) * sdu ) ) * cabs1( Xv, oX + ( ( i - 1 ) * sx1 ) + ( j * sx2 ) ) + cabs1( dv, oD + ( i * sd ) ) * cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) ) + cabs1( DLv, oDL + ( i * sdl ) ) * cabs1( Xv, oX + ( ( i + 1 ) * sx1 ) + ( j * sx2 ) );
				}
				RWORK[ offsetRWork + ( ( N - 1 ) * strideRWork ) ] = cabs1( Bv, oB + ( ( N - 1 ) * sb1 ) + ( j * sb2 ) ) + cabs1( DUv, oDU + ( ( N - 2 ) * sdu ) ) * cabs1( Xv, oX + ( ( N - 2 ) * sx1 ) + ( j * sx2 ) ) + cabs1( dv, oD + ( ( N - 1 ) * sd ) ) * cabs1( Xv, oX + ( ( N - 1 ) * sx1 ) + ( j * sx2 ) );
			}

			// Compute backward error BERR(j)
			s = 0.0;
			for ( i = 0; i < N; i++ ) {
				if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
					s = maxnum( s, cabs1( WORKv, oW + ( i * sw ) ) / RWORK[ offsetRWork + ( i * strideRWork ) ] );
				} else {
					s = maxnum( s, ( cabs1( WORKv, oW + ( i * sw ) ) + safe1 ) / ( RWORK[ offsetRWork + ( i * strideRWork ) ] + safe1 ) );
				}
			}
			BERR[ offsetBERR + ( j * strideBERR ) ] = s;

			// Test stopping criterion
			if ( s > EPS && ( 2.0 * s ) <= lstres && count <= ITMAX ) {
				// Solve op(A) * dx = R using the LU factorization
				// Zgttrs expects Float64-based strides for B
				zgttrs( trans, N, 1, DLF, strideDLF, offsetDLF, DF, strideDF, offsetDF, DUF, strideDUF, offsetDUF, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );

				// X(:,j) += correction
				zaxpy( N, CONE, WORK, strideWork, offsetWork, X, strideX1, offsetX + ( j * strideX2 ) );

				lstres = s;
				count += 1;
			} else {
				break;
			}
		}

		// Bound error from formula using zlacn2 to estimate the infinity-norm

		// Set up RWORK(0:N-1) for the error bound estimation
		for ( i = 0; i < N; i++ ) {
			if ( RWORK[ offsetRWork + ( i * strideRWork ) ] > safe2 ) {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] );
			} else {
				RWORK[ offsetRWork + ( i * strideRWork ) ] = cabs1( WORKv, oW + ( i * sw ) ) + ( nz * EPS * RWORK[ offsetRWork + ( i * strideRWork ) ] ) + safe1;
			}
		}

		KASE[ 0 ] = 0;

		// zlacn2 reverse communication loop
		while ( true ) {
			EST[ 0 ] = FERR[ offsetFERR + ( j * strideFERR ) ];
			zlacn2( N, WORK, strideWork, offsetWork + ( N * strideWork ), WORK, strideWork, offsetWork, EST, KASE, ISAVE, 1, 0 );
			FERR[ offsetFERR + ( j * strideFERR ) ] = EST[ 0 ];

			if ( KASE[ 0 ] === 0 ) {
				break;
			}

			if ( KASE[ 0 ] === 1 ) {
				// Multiply by diag(W) * inv(op(A)^H)
				zgttrs( transt, N, 1, DLF, strideDLF, offsetDLF, DF, strideDF, offsetDF, DUF, strideDUF, offsetDUF, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i)  -- real scalar times complex
					mp = oW + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = WORKv[ mp ];
					wim = WORKv[ mp + 1 ];
					WORKv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					WORKv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
			} else {
				// Multiply by diag(W) then solve with inv(op(A))
				for ( i = 0; i < N; i++ ) {
					// WORK(i) = RWORK(i) * WORK(i)  -- real scalar times complex
					mp = oW + ( i * sw );
					rwk = RWORK[ offsetRWork + ( i * strideRWork ) ];
					wre = WORKv[ mp ];
					wim = WORKv[ mp + 1 ];
					WORKv[ mp ] = mixed.rmulRe( rwk, wre, wim );
					WORKv[ mp + 1 ] = mixed.rmulIm( rwk, wre, wim );
				}
				zgttrs( transn, N, 1, DLF, strideDLF, offsetDLF, DF, strideDF, offsetDF, DUF, strideDUF, offsetDUF, DU2, strideDU2, offsetDU2, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
			}
		}

		// Normalize: FERR(j) = EST / max_i(CABS1(X(i,j)))
		lstres = 0.0;
		for ( i = 0; i < N; i++ ) {
			lstres = maxnum( lstres, cabs1( Xv, oX + ( i * sx1 ) + ( j * sx2 ) ) );
		}
		if ( lstres !== 0.0 ) {
			FERR[ offsetFERR + ( j * strideFERR ) ] /= lstres;
		}
	}

	return 0;
}


// EXPORTS //

export default zgtrfs;
