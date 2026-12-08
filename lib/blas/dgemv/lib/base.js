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

// VARIABLES //

// Strip width for a transpose of row-major A; STRIP holds one strip of dot products (fixed size, not workspace):
const NS = 4096;
const STRIP = new Float64Array( NS );

// Below this many elements of A, a transpose of row-major A walks the large stride instead (cheaper than the strip at small sizes, same result):
const STRIP_MIN = 4096;


// MAIN //

/**
* Performs one of the matrix-vector operations y := α·A·x + β·y, or y := α·Aᵀ·x + β·y.
*
* ## Method
*
* With `B = op(A)` (an `leny`-by-`lenx` matrix), the kernel walks B's
* unit-stride (or smallest-stride) dimension in the inner loop and
* register-blocks the other dimension four wide, keeping the reference's
* order of operations for each element of y:
*
* -   **no transpose**: `y(i) = (((y(i) + t(1)*B(i,1)) + t(2)*B(i,2)) + ...)`
*     with `t(j) = alpha*x(j)`, walked down four columns per pass when B's
*     columns are unit-stride and along four rows per pass (seeded with
*     `y(i)`) otherwise;
* -   **transpose**: each element of y adds `alpha` times a dot product
*     accumulated from zero. With the smaller stride along A's columns, four
*     outputs per pass; along A's rows (and at least 4096 elements), the dot
*     products for a strip of up to 4096 outputs are accumulated in a fixed
*     module-level buffer, four columns of B per pass, so the inner loop stays
*     unit-stride.
*
* @private
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} x - input vector
* @param {integer} strideX - `x` stride length
* @param {NonNegativeInteger} offsetX - starting `x` index
* @param {number} beta - scalar multiplier for y
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - `y` stride length
* @param {NonNegativeInteger} offsetY - starting `y` index
* @returns {Float64Array} `y`
*/
function dgemv( trans, M, N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let leny, lenx, sb1, sb2, s0, s1, s2, s3, t0, t1, t2, t3, xv, m4, a0, a1;
	let a2, a3, ix, iy, jx, jy, ic, nc, i, j, k;

	const noTrans = ( trans === 'no-transpose' );

	// Quick return if possible
	if ( M === 0 || N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return y;
	}

	// B = op(A) is `leny`-by-`lenx` with strides (sb1, sb2):
	if ( noTrans ) {
		leny = M;
		lenx = N;
		sb1 = strideA1;
		sb2 = strideA2;
	} else {
		leny = N;
		lenx = M;
		sb1 = strideA2;
		sb2 = strideA1;
	}

	// First form y := beta*y
	if ( beta !== 1.0 ) {
		iy = offsetY;
		if ( beta === 0.0 ) {
			for ( i = 0; i < leny; i++ ) {
				y[ iy ] = 0.0;
				iy += strideY;
			}
		} else {
			for ( i = 0; i < leny; i++ ) {
				y[ iy ] *= beta;
				iy += strideY;
			}
		}
	}
	if ( alpha === 0.0 ) {
		return y;
	}

	if ( noTrans && Math.abs( sb2 ) <= Math.abs( sb1 ) ) {
		// Rows of B are unit-stride: walk four rows per pass, each seeded with y[i] and accumulated in the reference's order: y[i] = y[i] + (alpha*x[j])*B[i,j] for j = 0, 1, ...
		m4 = leny - ( leny % 4 );
		iy = offsetY;
		for ( i = 0; i < m4; i += 4 ) {
			s0 = y[ iy ];
			s1 = y[ iy + strideY ];
			s2 = y[ iy + ( 2 * strideY ) ];
			s3 = y[ iy + ( 3 * strideY ) ];
			a0 = offsetA + ( i * sb1 );
			a1 = a0 + sb1;
			a2 = a1 + sb1;
			a3 = a2 + sb1;
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				xv = alpha * x[ ix ];
				s0 += xv * A[ a0 ];
				s1 += xv * A[ a1 ];
				s2 += xv * A[ a2 ];
				s3 += xv * A[ a3 ];
				a0 += sb2;
				a1 += sb2;
				a2 += sb2;
				a3 += sb2;
				ix += strideX;
			}
			y[ iy ] = s0;
			y[ iy + strideY ] = s1;
			y[ iy + ( 2 * strideY ) ] = s2;
			y[ iy + ( 3 * strideY ) ] = s3;
			iy += 4 * strideY;
		}
		for ( ; i < leny; i++ ) {
			s0 = y[ iy ];
			a0 = offsetA + ( i * sb1 );
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				s0 += ( alpha * x[ ix ] ) * A[ a0 ];
				a0 += sb2;
				ix += strideX;
			}
			y[ iy ] = s0;
			iy += strideY;
		}
	} else if ( !noTrans && ( Math.abs( sb2 ) <= Math.abs( sb1 ) || lenx * leny < STRIP_MIN ) ) {
		// Transpose, rows of B unit-stride, or a small problem in any layout (the reference's order): y[i] += alpha * dot(B[i,:], x), four rows per pass
		m4 = leny - ( leny % 4 );
		iy = offsetY;
		for ( i = 0; i < m4; i += 4 ) {
			s0 = 0.0;
			s1 = 0.0;
			s2 = 0.0;
			s3 = 0.0;
			a0 = offsetA + ( i * sb1 );
			a1 = a0 + sb1;
			a2 = a1 + sb1;
			a3 = a2 + sb1;
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				xv = x[ ix ];
				s0 += A[ a0 ] * xv;
				s1 += A[ a1 ] * xv;
				s2 += A[ a2 ] * xv;
				s3 += A[ a3 ] * xv;
				a0 += sb2;
				a1 += sb2;
				a2 += sb2;
				a3 += sb2;
				ix += strideX;
			}
			y[ iy ] += alpha * s0;
			y[ iy + strideY ] += alpha * s1;
			y[ iy + ( 2 * strideY ) ] += alpha * s2;
			y[ iy + ( 3 * strideY ) ] += alpha * s3;
			iy += 4 * strideY;
		}
		for ( ; i < leny; i++ ) {
			s0 = 0.0;
			a0 = offsetA + ( i * sb1 );
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				s0 += A[ a0 ] * x[ ix ];
				a0 += sb2;
				ix += strideX;
			}
			y[ iy ] += alpha * s0;
			iy += strideY;
		}
	} else if ( noTrans ) {
		// Columns of B unit-stride: y += alpha*x[j]*B[:,j], four columns per pass, each y[i] taking the four products one at a time, left to right (the reference order)
		m4 = lenx - ( lenx % 4 );
		jx = offsetX;
		for ( j = 0; j < m4; j += 4 ) {
			t0 = alpha * x[ jx ];
			t1 = alpha * x[ jx + strideX ];
			t2 = alpha * x[ jx + ( 2 * strideX ) ];
			t3 = alpha * x[ jx + ( 3 * strideX ) ];
			a0 = offsetA + ( j * sb2 );
			a1 = a0 + sb2;
			a2 = a1 + sb2;
			a3 = a2 + sb2;
			jy = offsetY;
			for ( i = 0; i < leny; i++ ) {
				y[ jy ] = y[ jy ] + ( t0 * A[ a0 ] ) + ( t1 * A[ a1 ] ) + ( t2 * A[ a2 ] ) + ( t3 * A[ a3 ] );
				a0 += sb1;
				a1 += sb1;
				a2 += sb1;
				a3 += sb1;
				jy += strideY;
			}
			jx += 4 * strideX;
		}
		for ( ; j < lenx; j++ ) {
			t0 = alpha * x[ jx ];
			a0 = offsetA + ( j * sb2 );
			jy = offsetY;
			for ( i = 0; i < leny; i++ ) {
				y[ jy ] += t0 * A[ a0 ];
				a0 += sb1;
				jy += strideY;
			}
			jx += strideX;
		}
	} else {
		// Transpose, columns of B unit-stride: for one strip of up to NS outputs at a time, accumulate the reference's dot products w[k] = ((0 + B[k,0]*x[0]) + B[k,1]*x[1]) + ... in STRIP, four columns per pass taken left to right, then y[k] += alpha*w[k]
		m4 = lenx - ( lenx % 4 );
		for ( ic = 0; ic < leny; ic += NS ) {
			nc = ( leny - ic < NS ) ? leny - ic : NS;
			for ( k = 0; k < nc; k++ ) {
				STRIP[ k ] = 0.0;
			}
			jx = offsetX;
			for ( j = 0; j < m4; j += 4 ) {
				t0 = x[ jx ];
				t1 = x[ jx + strideX ];
				t2 = x[ jx + ( 2 * strideX ) ];
				t3 = x[ jx + ( 3 * strideX ) ];
				a0 = offsetA + ( ic * sb1 ) + ( j * sb2 );
				a1 = a0 + sb2;
				a2 = a1 + sb2;
				a3 = a2 + sb2;
				for ( k = 0; k < nc; k++ ) {
					STRIP[ k ] = STRIP[ k ] + ( A[ a0 ] * t0 ) + ( A[ a1 ] * t1 ) + ( A[ a2 ] * t2 ) + ( A[ a3 ] * t3 );
					a0 += sb1;
					a1 += sb1;
					a2 += sb1;
					a3 += sb1;
				}
				jx += 4 * strideX;
			}
			for ( ; j < lenx; j++ ) {
				t0 = x[ jx ];
				a0 = offsetA + ( ic * sb1 ) + ( j * sb2 );
				for ( k = 0; k < nc; k++ ) {
					STRIP[ k ] += A[ a0 ] * t0;
					a0 += sb1;
				}
				jx += strideX;
			}
			iy = offsetY + ( ic * strideY );
			for ( k = 0; k < nc; k++ ) {
				y[ iy ] += alpha * STRIP[ k ];
				iy += strideY;
			}
		}
	}
	return y;
}


// EXPORTS //

export default dgemv;
