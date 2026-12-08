/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import { reinterpret, real, imag } from '../../../../lib/util.js';


// VARIABLES //

// Strip width in complex elements; STRIP holds one strip of interleaved doubles (fixed size, not workspace):
const NS = 2048;
const STRIP = new Float64Array( 4096 );

// Transpose ops on fewer elements than this always take the dot form, skipping the strip setup:
const DOT_MAX = 4096;


// MAIN //

/**
* Performs one of the matrix-vector operations y := α·A·x + β·y, or y := α·Aᵀ·x + β·y, or y := α·Aᴴ·x + β·y.
*
* ## Method
*
* All three ops are folded into a single layout-adaptive kernel. With
* `B = op(A)` (a `leny`-by-`lenx` logical matrix) the transpose is absorbed
* into a swap of the two logical strides `(sb1, sb2)`, and the conjugate
* (`A**H`) is absorbed by flipping the sign of the imaginary product terms in
* the inner loop — a branch hoisted out of the loop, never a per-element
* multiply. Storage is the interleaved real/imag Float64 view, so every logical
* stride is expressed in doubles (2x the complex stride).
*
* Every form keeps the reference's per-element order, so results match
* reference BLAS bit for bit; the forms differ only in how they walk memory
* (each walks B's smaller-stride dimension in the inner loop and blocks the
* other four wide):
*
* -   no-transpose, B's columns unit-stride: **axpy form**, four columns of B
*     per pass, each term `(alpha*x[l])*B[k,l]` added into `y[k]` in turn;
* -   no-transpose, B's rows unit-stride: the same terms in the same order,
*     four rows of B per pass seeded from `y`, with the products `alpha*x[l]`
*     precomputed into a fixed-size strip buffer;
* -   transpose, B's rows unit-stride (or a small matrix): **dot form**, four
*     rows of B per pass, each sum started from zero and scaled by `alpha`
*     once;
* -   transpose, B's columns unit-stride: the same sums, accumulated for a
*     strip of outputs at a time in the strip buffer while walking four
*     columns of B per pass, then scaled by `alpha` once.
*
* @private
* @param {TransposeOperation} trans - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {Complex128} alpha - complex scalar
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} x - complex input vector
* @param {integer} strideX - stride for x (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (in complex elements)
* @param {Complex128} beta - complex scalar
* @param {Complex128Array} y - complex input/output vector
* @param {integer} strideY - stride for y (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for y (in complex elements)
* @returns {Complex128Array} `y`
*/
function zgemv( trans, M, N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let noConj, leny, lenx, sb1, sb2, s0r, s0i, s1r, s1i, s2r, s2i, s3r, s3i;
	let t0r, t0i, t1r, t1i, t2r, t2i, t3r, t3i, b0r, b0i, b1r, b1i, b2r, b2i;
	let b3r, b3i, xr, xi, yr, yi, tR, tI, m4, a0, a1, a2, a3, ix, iy, jx, i, j;
	let x0r, x0i, x1r, x1i, x2r, x2i, x3r, x3i, rowsUnit, isN, jc, nc, k;

	if ( M === 0 || N === 0 ) {
		return y;
	}

	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const betaR = real( beta );
	const betaI = imag( beta );

	// Quick return if alpha=0 and beta=1:
	if ( alphaR === 0.0 && alphaI === 0.0 && betaR === 1.0 && betaI === 0.0 ) {
		return y;
	}

	// Get Float64Array views and convert offsets to doubles:
	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const xv = reinterpret( x, 0 );
	const oX = offsetX * 2;
	const yv = reinterpret( y, 0 );
	const oY = offsetY * 2;

	// Vector strides in complex elements -> doubles:
	const sx = strideX * 2;
	const sy = strideY * 2;

	// B = op(A) is `leny`-by-`lenx` with logical (double) strides (sb1, sb2);
	// `noConj` is false only for the conjugate-transpose op:
	if ( trans === 'no-transpose' ) {
		leny = M;
		lenx = N;
		sb1 = strideA1 * 2;
		sb2 = strideA2 * 2;
		noConj = true;
	} else {
		leny = N;
		lenx = M;
		sb1 = strideA2 * 2;
		sb2 = strideA1 * 2;
		noConj = ( trans === 'transpose' );
	}

	// First form y := beta*y:
	if ( betaR !== 1.0 || betaI !== 0.0 ) {
		iy = oY;
		if ( betaR === 0.0 && betaI === 0.0 ) {
			for ( i = 0; i < leny; i++ ) {
				yv[ iy ] = 0.0;
				yv[ iy + 1 ] = 0.0;
				iy += sy;
			}
		} else {
			for ( i = 0; i < leny; i++ ) {
				tR = ( betaR * yv[ iy ] ) - ( betaI * yv[ iy + 1 ] );
				tI = ( betaR * yv[ iy + 1 ] ) + ( betaI * yv[ iy ] );
				yv[ iy ] = tR;
				yv[ iy + 1 ] = tI;
				iy += sy;
			}
		}
	}

	if ( alphaR === 0.0 && alphaI === 0.0 ) {
		return y;
	}

	isN = ( trans === 'no-transpose' );
	rowsUnit = ( ( sb2 < 0 ? -sb2 : sb2 ) <= ( sb1 < 0 ? -sb1 : sb1 ) );
	if ( !isN && ( rowsUnit || lenx * leny < DOT_MAX ) ) {
		// Dot form: y[k] += alpha * sum_l B[k,l]*x[l], four rows k per pass.
		m4 = leny - ( leny % 4 );
		iy = oY;
		for ( i = 0; i < m4; i += 4 ) {
			s0r = 0.0;
			s0i = 0.0;
			s1r = 0.0;
			s1i = 0.0;
			s2r = 0.0;
			s2i = 0.0;
			s3r = 0.0;
			s3i = 0.0;
			a0 = oA + ( i * sb1 );
			a1 = a0 + sb1;
			a2 = a1 + sb1;
			a3 = a2 + sb1;
			ix = oX;
			if ( noConj ) {
				for ( j = 0; j < lenx; j++ ) {
					xr = xv[ ix ];
					xi = xv[ ix + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( b0r * xr ) - ( b0i * xi );
					s0i += ( b0r * xi ) + ( b0i * xr );
					b1r = Av[ a1 ];
					b1i = Av[ a1 + 1 ];
					s1r += ( b1r * xr ) - ( b1i * xi );
					s1i += ( b1r * xi ) + ( b1i * xr );
					b2r = Av[ a2 ];
					b2i = Av[ a2 + 1 ];
					s2r += ( b2r * xr ) - ( b2i * xi );
					s2i += ( b2r * xi ) + ( b2i * xr );
					b3r = Av[ a3 ];
					b3i = Av[ a3 + 1 ];
					s3r += ( b3r * xr ) - ( b3i * xi );
					s3i += ( b3r * xi ) + ( b3i * xr );
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
					ix += sx;
				}
			} else {
				// Conjugate: conj(a)*x has imag terms sign-flipped.
				for ( j = 0; j < lenx; j++ ) {
					xr = xv[ ix ];
					xi = xv[ ix + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( b0r * xr ) + ( b0i * xi );
					s0i += ( b0r * xi ) - ( b0i * xr );
					b1r = Av[ a1 ];
					b1i = Av[ a1 + 1 ];
					s1r += ( b1r * xr ) + ( b1i * xi );
					s1i += ( b1r * xi ) - ( b1i * xr );
					b2r = Av[ a2 ];
					b2i = Av[ a2 + 1 ];
					s2r += ( b2r * xr ) + ( b2i * xi );
					s2i += ( b2r * xi ) - ( b2i * xr );
					b3r = Av[ a3 ];
					b3i = Av[ a3 + 1 ];
					s3r += ( b3r * xr ) + ( b3i * xi );
					s3i += ( b3r * xi ) - ( b3i * xr );
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
					ix += sx;
				}
			}
			yv[ iy ] += ( alphaR * s0r ) - ( alphaI * s0i );
			yv[ iy + 1 ] += ( alphaR * s0i ) + ( alphaI * s0r );
			yv[ iy + sy ] += ( alphaR * s1r ) - ( alphaI * s1i );
			yv[ iy + sy + 1 ] += ( alphaR * s1i ) + ( alphaI * s1r );
			yv[ iy + ( 2 * sy ) ] += ( alphaR * s2r ) - ( alphaI * s2i );
			yv[ iy + ( 2 * sy ) + 1 ] += ( alphaR * s2i ) + ( alphaI * s2r );
			yv[ iy + ( 3 * sy ) ] += ( alphaR * s3r ) - ( alphaI * s3i );
			yv[ iy + ( 3 * sy ) + 1 ] += ( alphaR * s3i ) + ( alphaI * s3r );
			iy += 4 * sy;
		}
		for ( ; i < leny; i++ ) {
			s0r = 0.0;
			s0i = 0.0;
			a0 = oA + ( i * sb1 );
			ix = oX;
			if ( noConj ) {
				for ( j = 0; j < lenx; j++ ) {
					xr = xv[ ix ];
					xi = xv[ ix + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( b0r * xr ) - ( b0i * xi );
					s0i += ( b0r * xi ) + ( b0i * xr );
					a0 += sb2;
					ix += sx;
				}
			} else {
				for ( j = 0; j < lenx; j++ ) {
					xr = xv[ ix ];
					xi = xv[ ix + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( b0r * xr ) + ( b0i * xi );
					s0i += ( b0r * xi ) - ( b0i * xr );
					a0 += sb2;
					ix += sx;
				}
			}
			yv[ iy ] += ( alphaR * s0r ) - ( alphaI * s0i );
			yv[ iy + 1 ] += ( alphaR * s0i ) + ( alphaI * s0r );
			iy += sy;
		}
	} else if ( isN && !rowsUnit ) {
		// Axpy form: y += alpha*x[l]*B[:,l], four columns l per pass.
		m4 = lenx - ( lenx % 4 );
		jx = oX;
		for ( j = 0; j < m4; j += 4 ) {
			xr = xv[ jx ];
			xi = xv[ jx + 1 ];
			t0r = ( alphaR * xr ) - ( alphaI * xi );
			t0i = ( alphaR * xi ) + ( alphaI * xr );
			xr = xv[ jx + sx ];
			xi = xv[ jx + sx + 1 ];
			t1r = ( alphaR * xr ) - ( alphaI * xi );
			t1i = ( alphaR * xi ) + ( alphaI * xr );
			xr = xv[ jx + ( 2 * sx ) ];
			xi = xv[ jx + ( 2 * sx ) + 1 ];
			t2r = ( alphaR * xr ) - ( alphaI * xi );
			t2i = ( alphaR * xi ) + ( alphaI * xr );
			xr = xv[ jx + ( 3 * sx ) ];
			xi = xv[ jx + ( 3 * sx ) + 1 ];
			t3r = ( alphaR * xr ) - ( alphaI * xi );
			t3i = ( alphaR * xi ) + ( alphaI * xr );
			a0 = oA + ( j * sb2 );
			a1 = a0 + sb2;
			a2 = a1 + sb2;
			a3 = a2 + sb2;
			iy = oY;
			if ( noConj ) {
				for ( i = 0; i < leny; i++ ) {
					yr = yv[ iy ];
					yi = yv[ iy + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					yr += ( t0r * b0r ) - ( t0i * b0i );
					yi += ( t0r * b0i ) + ( t0i * b0r );
					b1r = Av[ a1 ];
					b1i = Av[ a1 + 1 ];
					yr += ( t1r * b1r ) - ( t1i * b1i );
					yi += ( t1r * b1i ) + ( t1i * b1r );
					b2r = Av[ a2 ];
					b2i = Av[ a2 + 1 ];
					yr += ( t2r * b2r ) - ( t2i * b2i );
					yi += ( t2r * b2i ) + ( t2i * b2r );
					b3r = Av[ a3 ];
					b3i = Av[ a3 + 1 ];
					yr += ( t3r * b3r ) - ( t3i * b3i );
					yi += ( t3r * b3i ) + ( t3i * b3r );
					yv[ iy ] = yr;
					yv[ iy + 1 ] = yi;
					a0 += sb1;
					a1 += sb1;
					a2 += sb1;
					a3 += sb1;
					iy += sy;
				}
			} else {
				for ( i = 0; i < leny; i++ ) {
					yr = yv[ iy ];
					yi = yv[ iy + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					yr += ( t0r * b0r ) + ( t0i * b0i );
					yi += ( t0i * b0r ) - ( t0r * b0i );
					b1r = Av[ a1 ];
					b1i = Av[ a1 + 1 ];
					yr += ( t1r * b1r ) + ( t1i * b1i );
					yi += ( t1i * b1r ) - ( t1r * b1i );
					b2r = Av[ a2 ];
					b2i = Av[ a2 + 1 ];
					yr += ( t2r * b2r ) + ( t2i * b2i );
					yi += ( t2i * b2r ) - ( t2r * b2i );
					b3r = Av[ a3 ];
					b3i = Av[ a3 + 1 ];
					yr += ( t3r * b3r ) + ( t3i * b3i );
					yi += ( t3i * b3r ) - ( t3r * b3i );
					yv[ iy ] = yr;
					yv[ iy + 1 ] = yi;
					a0 += sb1;
					a1 += sb1;
					a2 += sb1;
					a3 += sb1;
					iy += sy;
				}
			}
			jx += 4 * sx;
		}
		for ( ; j < lenx; j++ ) {
			xr = xv[ jx ];
			xi = xv[ jx + 1 ];
			t0r = ( alphaR * xr ) - ( alphaI * xi );
			t0i = ( alphaR * xi ) + ( alphaI * xr );
			a0 = oA + ( j * sb2 );
			iy = oY;
			if ( noConj ) {
				for ( i = 0; i < leny; i++ ) {
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					yv[ iy ] += ( t0r * b0r ) - ( t0i * b0i );
					yv[ iy + 1 ] += ( t0r * b0i ) + ( t0i * b0r );
					a0 += sb1;
					iy += sy;
				}
			} else {
				for ( i = 0; i < leny; i++ ) {
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					yv[ iy ] += ( t0r * b0r ) + ( t0i * b0i );
					yv[ iy + 1 ] += ( t0i * b0r ) - ( t0r * b0i );
					a0 += sb1;
					iy += sy;
				}
			}
			jx += sx;
		}
	} else if ( isN ) {
		// Seeded dot form: y[k] += (alpha*x[l])*B[k,l] for l in order, four rows k per pass, one strip of l at a time.
		m4 = leny - ( leny % 4 );
		for ( jc = 0; jc < lenx; jc += NS ) {
			nc = 2 * ( ( lenx - jc < NS ) ? lenx - jc : NS );
			ix = oX + ( jc * sx );
			for ( k = 0; k < nc; k += 2 ) {
				xr = xv[ ix ];
				xi = xv[ ix + 1 ];
				STRIP[ k ] = ( alphaR * xr ) - ( alphaI * xi );
				STRIP[ k + 1 ] = ( alphaR * xi ) + ( alphaI * xr );
				ix += sx;
			}
			iy = oY;
			for ( i = 0; i < m4; i += 4 ) {
				s0r = yv[ iy ];
				s0i = yv[ iy + 1 ];
				s1r = yv[ iy + sy ];
				s1i = yv[ iy + sy + 1 ];
				s2r = yv[ iy + ( 2 * sy ) ];
				s2i = yv[ iy + ( 2 * sy ) + 1 ];
				s3r = yv[ iy + ( 3 * sy ) ];
				s3i = yv[ iy + ( 3 * sy ) + 1 ];
				a0 = oA + ( i * sb1 ) + ( jc * sb2 );
				a1 = a0 + sb1;
				a2 = a1 + sb1;
				a3 = a2 + sb1;
				for ( k = 0; k < nc; k += 2 ) {
					tR = STRIP[ k ];
					tI = STRIP[ k + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( tR * b0r ) - ( tI * b0i );
					s0i += ( tR * b0i ) + ( tI * b0r );
					b1r = Av[ a1 ];
					b1i = Av[ a1 + 1 ];
					s1r += ( tR * b1r ) - ( tI * b1i );
					s1i += ( tR * b1i ) + ( tI * b1r );
					b2r = Av[ a2 ];
					b2i = Av[ a2 + 1 ];
					s2r += ( tR * b2r ) - ( tI * b2i );
					s2i += ( tR * b2i ) + ( tI * b2r );
					b3r = Av[ a3 ];
					b3i = Av[ a3 + 1 ];
					s3r += ( tR * b3r ) - ( tI * b3i );
					s3i += ( tR * b3i ) + ( tI * b3r );
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
				}
				yv[ iy ] = s0r;
				yv[ iy + 1 ] = s0i;
				yv[ iy + sy ] = s1r;
				yv[ iy + sy + 1 ] = s1i;
				yv[ iy + ( 2 * sy ) ] = s2r;
				yv[ iy + ( 2 * sy ) + 1 ] = s2i;
				yv[ iy + ( 3 * sy ) ] = s3r;
				yv[ iy + ( 3 * sy ) + 1 ] = s3i;
				iy += 4 * sy;
			}
			for ( ; i < leny; i++ ) {
				s0r = yv[ iy ];
				s0i = yv[ iy + 1 ];
				a0 = oA + ( i * sb1 ) + ( jc * sb2 );
				for ( k = 0; k < nc; k += 2 ) {
					tR = STRIP[ k ];
					tI = STRIP[ k + 1 ];
					b0r = Av[ a0 ];
					b0i = Av[ a0 + 1 ];
					s0r += ( tR * b0r ) - ( tI * b0i );
					s0i += ( tR * b0i ) + ( tI * b0r );
					a0 += sb2;
				}
				yv[ iy ] = s0r;
				yv[ iy + 1 ] = s0i;
				iy += sy;
			}
		}
	} else {
		// Strip-accumulated form: w[k] = sum_l B[k,l]*x[l] for one strip of k (four columns l per pass), then y[k] += alpha*w[k].
		m4 = lenx - ( lenx % 4 );
		for ( jc = 0; jc < leny; jc += NS ) {
			nc = 2 * ( ( leny - jc < NS ) ? leny - jc : NS );
			for ( k = 0; k < nc; k++ ) {
				STRIP[ k ] = 0.0;
			}
			jx = oX;
			for ( j = 0; j < m4; j += 4 ) {
				x0r = xv[ jx ];
				x0i = xv[ jx + 1 ];
				x1r = xv[ jx + sx ];
				x1i = xv[ jx + sx + 1 ];
				x2r = xv[ jx + ( 2 * sx ) ];
				x2i = xv[ jx + ( 2 * sx ) + 1 ];
				x3r = xv[ jx + ( 3 * sx ) ];
				x3i = xv[ jx + ( 3 * sx ) + 1 ];
				a0 = oA + ( jc * sb1 ) + ( j * sb2 );
				a1 = a0 + sb2;
				a2 = a1 + sb2;
				a3 = a2 + sb2;
				if ( noConj ) {
					for ( k = 0; k < nc; k += 2 ) {
						yr = STRIP[ k ];
						yi = STRIP[ k + 1 ];
						b0r = Av[ a0 ];
						b0i = Av[ a0 + 1 ];
						yr += ( b0r * x0r ) - ( b0i * x0i );
						yi += ( b0r * x0i ) + ( b0i * x0r );
						b1r = Av[ a1 ];
						b1i = Av[ a1 + 1 ];
						yr += ( b1r * x1r ) - ( b1i * x1i );
						yi += ( b1r * x1i ) + ( b1i * x1r );
						b2r = Av[ a2 ];
						b2i = Av[ a2 + 1 ];
						yr += ( b2r * x2r ) - ( b2i * x2i );
						yi += ( b2r * x2i ) + ( b2i * x2r );
						b3r = Av[ a3 ];
						b3i = Av[ a3 + 1 ];
						yr += ( b3r * x3r ) - ( b3i * x3i );
						yi += ( b3r * x3i ) + ( b3i * x3r );
						STRIP[ k ] = yr;
						STRIP[ k + 1 ] = yi;
						a0 += sb1;
						a1 += sb1;
						a2 += sb1;
						a3 += sb1;
					}
				} else {
					// Conjugate: conj(a)*x has imag terms sign-flipped.
					for ( k = 0; k < nc; k += 2 ) {
						yr = STRIP[ k ];
						yi = STRIP[ k + 1 ];
						b0r = Av[ a0 ];
						b0i = Av[ a0 + 1 ];
						yr += ( b0r * x0r ) + ( b0i * x0i );
						yi += ( b0r * x0i ) - ( b0i * x0r );
						b1r = Av[ a1 ];
						b1i = Av[ a1 + 1 ];
						yr += ( b1r * x1r ) + ( b1i * x1i );
						yi += ( b1r * x1i ) - ( b1i * x1r );
						b2r = Av[ a2 ];
						b2i = Av[ a2 + 1 ];
						yr += ( b2r * x2r ) + ( b2i * x2i );
						yi += ( b2r * x2i ) - ( b2i * x2r );
						b3r = Av[ a3 ];
						b3i = Av[ a3 + 1 ];
						yr += ( b3r * x3r ) + ( b3i * x3i );
						yi += ( b3r * x3i ) - ( b3i * x3r );
						STRIP[ k ] = yr;
						STRIP[ k + 1 ] = yi;
						a0 += sb1;
						a1 += sb1;
						a2 += sb1;
						a3 += sb1;
					}
				}
				jx += 4 * sx;
			}
			for ( ; j < lenx; j++ ) {
				x0r = xv[ jx ];
				x0i = xv[ jx + 1 ];
				a0 = oA + ( jc * sb1 ) + ( j * sb2 );
				if ( noConj ) {
					for ( k = 0; k < nc; k += 2 ) {
						b0r = Av[ a0 ];
						b0i = Av[ a0 + 1 ];
						STRIP[ k ] += ( b0r * x0r ) - ( b0i * x0i );
						STRIP[ k + 1 ] += ( b0r * x0i ) + ( b0i * x0r );
						a0 += sb1;
					}
				} else {
					for ( k = 0; k < nc; k += 2 ) {
						b0r = Av[ a0 ];
						b0i = Av[ a0 + 1 ];
						STRIP[ k ] += ( b0r * x0r ) + ( b0i * x0i );
						STRIP[ k + 1 ] += ( b0r * x0i ) - ( b0i * x0r );
						a0 += sb1;
					}
				}
				jx += sx;
			}
			iy = oY + ( jc * sy );
			for ( k = 0; k < nc; k += 2 ) {
				yv[ iy ] += ( alphaR * STRIP[ k ] ) - ( alphaI * STRIP[ k + 1 ] );
				yv[ iy + 1 ] += ( alphaR * STRIP[ k + 1 ] ) + ( alphaI * STRIP[ k ] );
				iy += sy;
			}
		}
	}
	return y;
}


// EXPORTS //

export default zgemv;
