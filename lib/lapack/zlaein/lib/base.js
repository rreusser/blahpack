/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, no-mixed-operators */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { imag, maxnum, real, reinterpret } from '../../../util.js';
import dzasum from '../../../blas/dzasum/lib/base.js';
import dznrm2 from '../../../blas/dznrm2/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zlatrs from './../../zlatrs/lib/base.js';
import zladiv from './../../zladiv/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TENTH = 1.0e-1;

// ZLADIV result X, which the reference keeps in a local:
const XDIV = new Complex128Array( 1 );
const XDIVV = reinterpret( XDIV, 0 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );


// MAIN //

/**
* Uses inverse iteration to find a right or left eigenvector of a complex upper Hessenberg matrix H corresponding to a specified eigenvalue W.
*
* ## Notes
*
* -   On entry, if NOINIT is true, the initial eigenvector is generated internally as EPS3; otherwise V is used as the initial vector. On exit, V contains the normalized eigenvector.
* -   B is a complex workspace matrix of order N (leading dimension at least N).
* -   RWORK is a real workspace of length N used by ZLATRS.
* -   Returns 0 on success, 1 if inverse iteration failed to converge.
*
* @private
* @param {boolean} rightv - if true, compute a right eigenvector; if false, a left eigenvector
* @param {boolean} noinit - if true, generate the initial vector internally; if false, use V as supplied
* @param {NonNegativeInteger} N - order of the matrix H
* @param {Complex128Array} H - upper Hessenberg matrix of order N
* @param {integer} strideH1 - stride of the first dimension of `H` (complex elements)
* @param {integer} strideH2 - stride of the second dimension of `H` (complex elements)
* @param {NonNegativeInteger} offsetH - starting index for `H` (complex elements)
* @param {Complex128} w - complex eigenvalue
* @param {Complex128Array} v - on entry, initial eigenvector (if noinit is false); on exit, normalized computed eigenvector
* @param {integer} strideV - stride length for `v` (complex elements)
* @param {NonNegativeInteger} offsetV - starting index for `v` (complex elements)
* @param {Complex128Array} B - workspace matrix of order N
* @param {integer} strideB1 - stride of the first dimension of `B` (complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (complex elements)
* @param {Float64Array} RWORK - real workspace of length N
* @param {integer} strideRWork - stride length for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @param {number} eps3 - small machine-dependent value used to perturb close eigenvalues
* @param {number} smlnum - a machine-dependent lower bound
* @returns {integer} info - 0 on success, 1 if inverse iteration failed to converge
*/
function zlaein( rightv, noinit, N, H, strideH1, strideH2, offsetH, w, v, strideV, offsetV, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork, eps3, smlnum ) {
	let bi1jIdx, bij1Idx, biiIdx, bjjIdx, bijIdx, absBii, absBjj, vnorm;
	/** @type {('no'|'yes')} */
	let normin;
	let rtemp, eiIdx, ejIdx, absEi, absEj, info, its, eiR, eiI, idx, xR;
	/** @type {TransposeOperation} */
	let trans;
	let xI, tR, tI, i, j;

	info = 0;

	if ( N <= 0 ) {
		return info;
	}

	// Complex-element strides/offsets converted to Float64:
	const sH1 = strideH1 * 2;
	const sH2 = strideH2 * 2;
	const sB1 = strideB1 * 2;
	const sB2 = strideB2 * 2;
	const sV = strideV * 2;
	const oH = offsetH * 2;
	const oB = offsetB * 2;
	const oV = offsetV * 2;

	const hv = reinterpret( H, 0 );
	const bv = reinterpret( B, 0 );
	const vv = reinterpret( v, 0 );

	const wr = real( w );
	const wi = imag( w );

	// ZLATRS scale is returned via length-1 array:
	const scale = SCALE;

	const rootn = Math.sqrt( N );
	const growto = TENTH / rootn;
	const nrmsml = maxnum( ONE, eps3 * rootn ) * smlnum;

	// Form B = H - w*I (copy upper triangle of H into B and subtract w on diagonal):
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < j; i++ ) {
			idx = oB + ( i * sB1 ) + ( j * sB2 );
			bv[ idx ] = hv[ oH + ( i * sH1 ) + ( j * sH2 ) ];
			bv[ idx + 1 ] = hv[ oH + ( i * sH1 ) + ( j * sH2 ) + 1 ];
		}
		idx = oB + ( j * sB1 ) + ( j * sB2 );
		bv[ idx ] = hv[ oH + ( j * sH1 ) + ( j * sH2 ) ] - wr;
		bv[ idx + 1 ] = hv[ oH + ( j * sH1 ) + ( j * sH2 ) + 1 ] - wi;
	}

	if ( noinit ) {
		// Initial vector := eps3.
		for ( i = 0; i < N; i++ ) {
			vv[ oV + ( i * sV ) ] = eps3;
			vv[ oV + ( i * sV ) + 1 ] = ZERO;
		}
	} else {
		// Scale supplied initial vector.
		vnorm = dznrm2( N, v, strideV, offsetV );
		zdscal( N, ( eps3 * rootn ) / maxnum( vnorm, nrmsml ), v, strideV, offsetV );
	}

	if ( rightv ) {
		// Reduce B to upper triangular by row operations from below (eliminate sub-diagonal).
		for ( i = 0; i < N - 1; i++ ) {
			biiIdx = oB + ( i * sB1 ) + ( i * sB2 );
			eiIdx = oH + ( ( i + 1 ) * sH1 ) + ( i * sH2 );
			eiR = hv[ eiIdx ];
			eiI = hv[ eiIdx + 1 ];
			absBii = Math.abs( bv[ biiIdx ] ) + Math.abs( bv[ biiIdx + 1 ] );
			absEi = Math.abs( eiR ) + Math.abs( eiI );
			if ( absBii < absEi ) {
				// Interchange rows i and i+1, and eliminate.
				// X = ZLADIV( B(i,i), EI ):
				zladiv( B, biiIdx / 2, H, eiIdx / 2, XDIV, 0 );
				xR = XDIVV[ 0 ];
				xI = XDIVV[ 1 ];

				// B(i,i) := EI
				bv[ biiIdx ] = eiR;
				bv[ biiIdx + 1 ] = eiI;
				for ( j = i + 1; j < N; j++ ) {
					bi1jIdx = oB + ( ( i + 1 ) * sB1 ) + ( j * sB2 );
					bijIdx = oB + ( i * sB1 ) + ( j * sB2 );
					tR = bv[ bi1jIdx ];
					tI = bv[ bi1jIdx + 1 ];

					// B(i+1,j) := B(i,j) - X*temp
					bv[ bi1jIdx ] = bv[ bijIdx ] - ( xR * tR - xI * tI );
					bv[ bi1jIdx + 1 ] = bv[ bijIdx + 1 ] - ( xR * tI + xI * tR );

					// B(i,j) := temp
					bv[ bijIdx ] = tR;
					bv[ bijIdx + 1 ] = tI;
				}
			} else {
				if ( bv[ biiIdx ] === ZERO && bv[ biiIdx + 1 ] === ZERO ) {
					bv[ biiIdx ] = eps3;
					bv[ biiIdx + 1 ] = ZERO;
				}
				// X = ZLADIV( EI, B(i,i) ):
				zladiv( H, eiIdx / 2, B, biiIdx / 2, XDIV, 0 );
				xR = XDIVV[ 0 ];
				xI = XDIVV[ 1 ];
				if ( xR !== ZERO || xI !== ZERO ) {
					for ( j = i + 1; j < N; j++ ) {
						bi1jIdx = oB + ( ( i + 1 ) * sB1 ) + ( j * sB2 );
						bijIdx = oB + ( i * sB1 ) + ( j * sB2 );

						// B(i+1,j) -= X * B(i,j)
						bv[ bi1jIdx ] -= ( xR * bv[ bijIdx ] ) - ( xI * bv[ bijIdx + 1 ] );
						bv[ bi1jIdx + 1 ] -= ( xR * bv[ bijIdx + 1 ] ) + ( xI * bv[ bijIdx ] );
					}
				}
			}
		}
		idx = oB + ( ( N - 1 ) * sB1 ) + ( ( N - 1 ) * sB2 );
		if ( bv[ idx ] === ZERO && bv[ idx + 1 ] === ZERO ) {
			bv[ idx ] = eps3;
			bv[ idx + 1 ] = ZERO;
		}
		trans = 'no-transpose';
	} else {
		// Reduce B to lower triangular by column operations from the right.
		for ( j = N - 1; j >= 1; j-- ) {
			bjjIdx = oB + ( j * sB1 ) + ( j * sB2 );
			ejIdx = oH + ( j * sH1 ) + ( ( j - 1 ) * sH2 );
			eiR = hv[ ejIdx ];
			eiI = hv[ ejIdx + 1 ];
			absBjj = Math.abs( bv[ bjjIdx ] ) + Math.abs( bv[ bjjIdx + 1 ] );
			absEj = Math.abs( eiR ) + Math.abs( eiI );
			if ( absBjj < absEj ) {
				// X = ZLADIV( B(j,j), EJ ):
				zladiv( B, bjjIdx / 2, H, ejIdx / 2, XDIV, 0 );
				xR = XDIVV[ 0 ];
				xI = XDIVV[ 1 ];
				bv[ bjjIdx ] = eiR;
				bv[ bjjIdx + 1 ] = eiI;
				for ( i = 0; i < j; i++ ) {
					bij1Idx = oB + ( i * sB1 ) + ( ( j - 1 ) * sB2 );
					bijIdx = oB + ( i * sB1 ) + ( j * sB2 );
					tR = bv[ bij1Idx ];
					tI = bv[ bij1Idx + 1 ];

					// B(i,j-1) := B(i,j) - X*temp
					bv[ bij1Idx ] = bv[ bijIdx ] - ( xR * tR - xI * tI );
					bv[ bij1Idx + 1 ] = bv[ bijIdx + 1 ] - ( xR * tI + xI * tR );

					// B(i,j) := temp
					bv[ bijIdx ] = tR;
					bv[ bijIdx + 1 ] = tI;
				}
			} else {
				if ( bv[ bjjIdx ] === ZERO && bv[ bjjIdx + 1 ] === ZERO ) {
					bv[ bjjIdx ] = eps3;
					bv[ bjjIdx + 1 ] = ZERO;
				}
				// X = ZLADIV( EJ, B(j,j) ):
				zladiv( H, ejIdx / 2, B, bjjIdx / 2, XDIV, 0 );
				xR = XDIVV[ 0 ];
				xI = XDIVV[ 1 ];
				if ( xR !== ZERO || xI !== ZERO ) {
					for ( i = 0; i < j; i++ ) {
						bij1Idx = oB + ( i * sB1 ) + ( ( j - 1 ) * sB2 );
						bijIdx = oB + ( i * sB1 ) + ( j * sB2 );

						// B(i,j-1) -= X * B(i,j)
						bv[ bij1Idx ] -= ( xR * bv[ bijIdx ] ) - ( xI * bv[ bijIdx + 1 ] );
						bv[ bij1Idx + 1 ] -= ( xR * bv[ bijIdx + 1 ] ) + ( xI * bv[ bijIdx ] );
					}
				}
			}
		}
		if ( bv[ oB ] === ZERO && bv[ oB + 1 ] === ZERO ) {
			bv[ oB ] = eps3;
			bv[ oB + 1 ] = ZERO;
		}
		trans = 'conjugate-transpose';
	}

	normin = 'no';
	for ( its = 0; its < N; its++ ) {
		zlatrs( 'upper', trans, 'non-unit', normin, N, B, strideB1, strideB2, offsetB, v, strideV, offsetV, scale, RWORK, strideRWork, offsetRWork );
		normin = 'yes';

		vnorm = dzasum( N, v, strideV, offsetV );
		if ( vnorm >= growto * scale[ 0 ] ) {
			// Converged.
			break;
		}

		// Choose new orthogonal starting vector and try again.
		rtemp = eps3 / ( rootn + ONE );
		vv[ oV ] = eps3;
		vv[ oV + 1 ] = ZERO;
		for ( i = 1; i < N; i++ ) {
			vv[ oV + ( i * sV ) ] = rtemp;
			vv[ oV + ( i * sV ) + 1 ] = ZERO;
		}
		// V(N-its) -= eps3*rootn  (Fortran V(N-ITS+1), 1-based, so JS index N-1-its)
		vv[ oV + ( ( N - 1 - its ) * sV ) ] -= eps3 * rootn;
	}
	if ( its >= N ) {
		info = 1;
	}

	// Normalize eigenvector so that its component of largest magnitude is 1.
	i = izamax( N, v, strideV, offsetV );
	zdscal( N, ONE / ( Math.abs( vv[ oV + ( i * sV ) ] ) + Math.abs( vv[ oV + ( i * sV ) + 1 ] ) ), v, strideV, offsetV );

	return info;
}


// EXPORTS //

export default zlaein;
