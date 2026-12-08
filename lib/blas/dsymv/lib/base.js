/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function, max-lines, max-depth */

// VARIABLES //

// Strip width of the row walks (a multiple of 4); STRIP holds the reference's column sums for one strip of columns (fixed size, not workspace):
const NS = 512;
const STRIP = new Float64Array( NS );

// From this order on, row-major A is walked along its rows (below it the strided column walk is as fast, same result):
const ROW_MIN = 128;


// FUNCTIONS //

/**
* Upper triangle walked down its columns, four columns per pass. Element `(i, j)`, `i <= j`, is at `offsetA + (i * sa1) + (j * sa2)`.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} sa1 - stride of the first dimension of `A`
* @param {integer} sa2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
*/
function columnsUpper( N, alpha, A, sa1, sa2, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let temp1, temp2, a0v, a1v, a2v, a3v, ia0, ia1, ia2, ia3, xv, s0, s1, s2;
	let s3, t0, t1, t2, t3, ia, ix, iy, jx, jy, i, j;

	const n4 = N - ( N % 4 );
	jx = offsetX;
	jy = offsetY;
	for ( j = 0; j < n4; j += 4 ) {
		t0 = alpha * x[ jx ];
		t1 = alpha * x[ jx + strideX ];
		t2 = alpha * x[ jx + ( 2 * strideX ) ];
		t3 = alpha * x[ jx + ( 3 * strideX ) ];
		s0 = 0.0;
		s1 = 0.0;
		s2 = 0.0;
		s3 = 0.0;
		ia0 = offsetA + ( j * sa2 );
		ia1 = ia0 + sa2;
		ia2 = ia1 + sa2;
		ia3 = ia2 + sa2;
		ix = offsetX;
		iy = offsetY;

		// Rectangular part: rows strictly above the 4x4 diagonal corner, columns j..j+3 added to y in column order:
		for ( i = 0; i < j; i++ ) {
			xv = x[ ix ];
			a0v = A[ ia0 ];
			a1v = A[ ia1 ];
			a2v = A[ ia2 ];
			a3v = A[ ia3 ];
			y[ iy ] = y[ iy ] + ( t0 * a0v ) + ( t1 * a1v ) + ( t2 * a2v ) + ( t3 * a3v );
			s0 += a0v * xv;
			s1 += a1v * xv;
			s2 += a2v * xv;
			s3 += a3v * xv;
			ia0 += sa1;
			ia1 += sa1;
			ia2 += sa1;
			ia3 += sa1;
			ix += strideX;
			iy += strideY;
		}
		// 4x4 diagonal corner (pointers now sit at row `j` of each column). Column j: diagonal only:
		y[ jy ] = y[ jy ] + ( t0 * A[ ia0 ] ) + ( alpha * s0 );

		// Column j+1: row j, then diagonal:
		a0v = A[ ia1 ];
		y[ jy ] += t1 * a0v;
		s1 += a0v * x[ ix ];
		y[ jy + strideY ] = y[ jy + strideY ] + ( t1 * A[ ia1 + sa1 ] ) + ( alpha * s1 );

		// Column j+2: rows j, j+1, then diagonal:
		a0v = A[ ia2 ];
		a1v = A[ ia2 + sa1 ];
		y[ jy ] += t2 * a0v;
		y[ jy + strideY ] += t2 * a1v;
		s2 = s2 + ( a0v * x[ ix ] ) + ( a1v * x[ ix + strideX ] );
		y[ jy + ( 2 * strideY ) ] = y[ jy + ( 2 * strideY ) ] + ( t2 * A[ ia2 + ( 2 * sa1 ) ] ) + ( alpha * s2 );

		// Column j+3: rows j, j+1, j+2, then diagonal:
		a0v = A[ ia3 ];
		a1v = A[ ia3 + sa1 ];
		a2v = A[ ia3 + ( 2 * sa1 ) ];
		y[ jy ] += t3 * a0v;
		y[ jy + strideY ] += t3 * a1v;
		y[ jy + ( 2 * strideY ) ] += t3 * a2v;
		s3 = s3 + ( a0v * x[ ix ] ) + ( a1v * x[ ix + strideX ] ) + ( a2v * x[ ix + ( 2 * strideX ) ] );
		y[ jy + ( 3 * strideY ) ] = y[ jy + ( 3 * strideY ) ] + ( t3 * A[ ia3 + ( 3 * sa1 ) ] ) + ( alpha * s3 );

		jx += 4 * strideX;
		jy += 4 * strideY;
	}
	// Scalar remainder columns (reference upper loop):
	for ( ; j < N; j++ ) {
		temp1 = alpha * x[ jx ];
		temp2 = 0.0;
		ix = offsetX;
		iy = offsetY;
		ia = offsetA + ( j * sa2 );
		for ( i = 0; i < j; i++ ) {
			y[ iy ] += temp1 * A[ ia ];
			temp2 += A[ ia ] * x[ ix ];
			ia += sa1;
			ix += strideX;
			iy += strideY;
		}
		y[ jy ] = y[ jy ] + ( temp1 * A[ ia ] ) + ( alpha * temp2 );
		jx += strideX;
		jy += strideY;
	}
}

/**
* Lower triangle walked down its columns, four columns per pass. Element `(i, j)`, `i >= j`, is at `offsetA + (i * sa1) + (j * sa2)`.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} sa1 - stride of the first dimension of `A`
* @param {integer} sa2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
*/
function columnsLower( N, alpha, A, sa1, sa2, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let temp1, temp2, a0v, a1v, a2v, a3v, ia0, ia1, ia2, ia3, xv, s0, s1, s2;
	let s3, t0, t1, t2, t3, ia, ix, iy, jx, jy, i, j;

	const n4 = N - ( N % 4 );
	jx = offsetX;
	jy = offsetY;
	for ( j = 0; j < n4; j += 4 ) {
		t0 = alpha * x[ jx ];
		t1 = alpha * x[ jx + strideX ];
		t2 = alpha * x[ jx + ( 2 * strideX ) ];
		t3 = alpha * x[ jx + ( 3 * strideX ) ];
		s0 = 0.0;
		s1 = 0.0;
		s2 = 0.0;
		s3 = 0.0;

		// 4x4 diagonal corner, reference-style scalar. Column j: diagonal, then rows j+1..j+3:
		ia = offsetA + ( j * sa1 ) + ( j * sa2 );
		y[ jy ] += t0 * A[ ia ];
		a0v = A[ ia + sa1 ];
		a1v = A[ ia + ( 2 * sa1 ) ];
		a2v = A[ ia + ( 3 * sa1 ) ];
		y[ jy + strideY ] += t0 * a0v;
		y[ jy + ( 2 * strideY ) ] += t0 * a1v;
		y[ jy + ( 3 * strideY ) ] += t0 * a2v;
		s0 = s0 + ( a0v * x[ jx + strideX ] ) + ( a1v * x[ jx + ( 2 * strideX ) ] ) + ( a2v * x[ jx + ( 3 * strideX ) ] );

		// Column j+1: diagonal, then rows j+2, j+3:
		ia += sa1 + sa2;
		y[ jy + strideY ] += t1 * A[ ia ];
		a0v = A[ ia + sa1 ];
		a1v = A[ ia + ( 2 * sa1 ) ];
		y[ jy + ( 2 * strideY ) ] += t1 * a0v;
		y[ jy + ( 3 * strideY ) ] += t1 * a1v;
		s1 = s1 + ( a0v * x[ jx + ( 2 * strideX ) ] ) + ( a1v * x[ jx + ( 3 * strideX ) ] );

		// Column j+2: diagonal, then row j+3:
		ia += sa1 + sa2;
		y[ jy + ( 2 * strideY ) ] += t2 * A[ ia ];
		a0v = A[ ia + sa1 ];
		y[ jy + ( 3 * strideY ) ] += t2 * a0v;
		s2 += a0v * x[ jx + ( 3 * strideX ) ];

		// Column j+3: diagonal only:
		ia += sa1 + sa2;
		y[ jy + ( 3 * strideY ) ] += t3 * A[ ia ];

		// Rectangular part: rows strictly below the 4x4 diagonal corner, columns j..j+3 added to y in column order:
		ia0 = offsetA + ( j * sa2 ) + ( ( j + 4 ) * sa1 );
		ia1 = ia0 + sa2;
		ia2 = ia1 + sa2;
		ia3 = ia2 + sa2;
		ix = jx + ( 4 * strideX );
		iy = jy + ( 4 * strideY );
		for ( i = j + 4; i < N; i++ ) {
			xv = x[ ix ];
			a0v = A[ ia0 ];
			a1v = A[ ia1 ];
			a2v = A[ ia2 ];
			a3v = A[ ia3 ];
			y[ iy ] = y[ iy ] + ( t0 * a0v ) + ( t1 * a1v ) + ( t2 * a2v ) + ( t3 * a3v );
			s0 += a0v * xv;
			s1 += a1v * xv;
			s2 += a2v * xv;
			s3 += a3v * xv;
			ia0 += sa1;
			ia1 += sa1;
			ia2 += sa1;
			ia3 += sa1;
			ix += strideX;
			iy += strideY;
		}
		y[ jy ] += alpha * s0;
		y[ jy + strideY ] += alpha * s1;
		y[ jy + ( 2 * strideY ) ] += alpha * s2;
		y[ jy + ( 3 * strideY ) ] += alpha * s3;

		jx += 4 * strideX;
		jy += 4 * strideY;
	}
	// Scalar remainder columns (reference lower loop):
	for ( ; j < N; j++ ) {
		temp1 = alpha * x[ jx ];
		temp2 = 0.0;
		ia = offsetA + ( j * sa1 ) + ( j * sa2 );
		y[ jy ] += temp1 * A[ ia ];
		ix = jx;
		iy = jy;
		for ( i = j + 1; i < N; i++ ) {
			ia += sa1;
			ix += strideX;
			iy += strideY;
			y[ iy ] += temp1 * A[ ia ];
			temp2 += A[ ia ] * x[ ix ];
		}
		y[ jy ] += alpha * temp2;
		jx += strideX;
		jy += strideY;
	}
}

/**
* Upper triangle walked along its rows, one strip of `NS` columns at a time, four rows per pass. Element `(i, j)`, `i <= j`, is at `offsetA + (i * sa1) + (j * sa2)`.
*
* Each element of y gets the reference's chain `((y(i) + t(i)*A(i,i)) + alpha*s(i)) + t(i+1)*A(i,i+1) + ...`, with `t(j) = alpha*x(j)`, carried in y from strip to strip; `s(j) = A(1,j)*x(1) + ... + A(j-1,j)*x(j-1)`, summed in row order from zero, lives in `STRIP` while its column is in the strip.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} sa1 - stride of the first dimension of `A`
* @param {integer} sa2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
*/
function rowsUpper( N, alpha, A, sa1, sa2, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let a0, a1, a2, a3, c0, c1, c2, c3, x0, x1, x2, x3, tj, v0, v1, v2, v3;
	let ia, ix, iy, jx, j0, j1, m4, i, j, k;

	for ( j0 = 0; j0 < N; j0 += NS ) {
		j1 = Math.min( j0 + NS, N );
		STRIP.fill( 0.0, 0, j1 - j0 );
		ix = offsetX;
		iy = offsetY;

		// Rows above the strip (j0 is a multiple of 4), four per pass: continue their chains with the strip's columns:
		for ( i = 0; i < j0; i += 4 ) {
			x0 = x[ ix ];
			x1 = x[ ix + strideX ];
			x2 = x[ ix + ( 2 * strideX ) ];
			x3 = x[ ix + ( 3 * strideX ) ];
			c0 = y[ iy ];
			c1 = y[ iy + strideY ];
			c2 = y[ iy + ( 2 * strideY ) ];
			c3 = y[ iy + ( 3 * strideY ) ];
			a0 = offsetA + ( i * sa1 ) + ( j0 * sa2 );
			a1 = a0 + sa1;
			a2 = a1 + sa1;
			a3 = a2 + sa1;
			jx = offsetX + ( j0 * strideX );
			for ( k = 0; k < j1 - j0; k++ ) {
				tj = alpha * x[ jx ];
				v0 = A[ a0 ];
				v1 = A[ a1 ];
				v2 = A[ a2 ];
				v3 = A[ a3 ];
				c0 += tj * v0;
				c1 += tj * v1;
				c2 += tj * v2;
				c3 += tj * v3;
				STRIP[ k ] = STRIP[ k ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
				a0 += sa2;
				a1 += sa2;
				a2 += sa2;
				a3 += sa2;
				jx += strideX;
			}
			y[ iy ] = c0;
			y[ iy + strideY ] = c1;
			y[ iy + ( 2 * strideY ) ] = c2;
			y[ iy + ( 3 * strideY ) ] = c3;
			ix += 4 * strideX;
			iy += 4 * strideY;
		}
		// Rows of the strip, four per pass: 4x4 diagonal corner row by row, then the columns to the right within the strip:
		m4 = j1 - ( ( j1 - j0 ) % 4 );
		for ( ; i < m4; i += 4 ) {
			k = i - j0;
			x0 = x[ ix ];
			x1 = x[ ix + strideX ];
			x2 = x[ ix + ( 2 * strideX ) ];
			x3 = x[ ix + ( 3 * strideX ) ];
			ia = offsetA + ( i * sa1 ) + ( i * sa2 );
			c0 = y[ iy ] + ( ( alpha * x0 ) * A[ ia ] ) + ( alpha * STRIP[ k ] );
			v0 = A[ ia + sa2 ];
			v1 = A[ ia + ( 2 * sa2 ) ];
			v2 = A[ ia + ( 3 * sa2 ) ];
			c0 += ( alpha * x1 ) * v0;
			c0 += ( alpha * x2 ) * v1;
			c0 += ( alpha * x3 ) * v2;
			STRIP[ k + 1 ] += v0 * x0;
			STRIP[ k + 2 ] += v1 * x0;
			STRIP[ k + 3 ] += v2 * x0;
			ia += sa1 + sa2;
			c1 = y[ iy + strideY ] + ( ( alpha * x1 ) * A[ ia ] ) + ( alpha * STRIP[ k + 1 ] );
			v0 = A[ ia + sa2 ];
			v1 = A[ ia + ( 2 * sa2 ) ];
			c1 += ( alpha * x2 ) * v0;
			c1 += ( alpha * x3 ) * v1;
			STRIP[ k + 2 ] += v0 * x1;
			STRIP[ k + 3 ] += v1 * x1;
			ia += sa1 + sa2;
			c2 = y[ iy + ( 2 * strideY ) ] + ( ( alpha * x2 ) * A[ ia ] ) + ( alpha * STRIP[ k + 2 ] );
			v0 = A[ ia + sa2 ];
			c2 += ( alpha * x3 ) * v0;
			STRIP[ k + 3 ] += v0 * x2;
			ia += sa1 + sa2;
			c3 = y[ iy + ( 3 * strideY ) ] + ( ( alpha * x3 ) * A[ ia ] ) + ( alpha * STRIP[ k + 3 ] );

			a0 = offsetA + ( i * sa1 ) + ( ( i + 4 ) * sa2 );
			a1 = a0 + sa1;
			a2 = a1 + sa1;
			a3 = a2 + sa1;
			jx = ix + ( 4 * strideX );
			for ( k += 4; k < j1 - j0; k++ ) {
				tj = alpha * x[ jx ];
				v0 = A[ a0 ];
				v1 = A[ a1 ];
				v2 = A[ a2 ];
				v3 = A[ a3 ];
				c0 += tj * v0;
				c1 += tj * v1;
				c2 += tj * v2;
				c3 += tj * v3;
				STRIP[ k ] = STRIP[ k ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
				a0 += sa2;
				a1 += sa2;
				a2 += sa2;
				a3 += sa2;
				jx += strideX;
			}
			y[ iy ] = c0;
			y[ iy + strideY ] = c1;
			y[ iy + ( 2 * strideY ) ] = c2;
			y[ iy + ( 3 * strideY ) ] = c3;
			ix += 4 * strideX;
			iy += 4 * strideY;
		}
		// Remaining rows of the last strip, one at a time:
		for ( ; i < j1; i++ ) {
			x0 = x[ ix ];
			ia = offsetA + ( i * sa1 ) + ( i * sa2 );
			c0 = y[ iy ] + ( ( alpha * x0 ) * A[ ia ] ) + ( alpha * STRIP[ i - j0 ] );
			jx = ix + strideX;
			for ( j = i + 1; j < j1; j++ ) {
				ia += sa2;
				c0 += ( alpha * x[ jx ] ) * A[ ia ];
				STRIP[ j - j0 ] += A[ ia ] * x0;
				jx += strideX;
			}
			y[ iy ] = c0;
			ix += strideX;
			iy += strideY;
		}
	}
}

/**
* Lower triangle walked along its rows, one strip of `NS` columns at a time, four rows per pass. Element `(i, j)`, `i >= j`, is at `offsetA + (i * sa1) + (j * sa2)`.
*
* Each element of y gets the reference's chain `(((y(i) + t(1)*A(i,1)) + ...) + t(i)*A(i,i)) + alpha*s(i)`, with `t(j) = alpha*x(j)`, carried in y from strip to strip; `s(j) = A(j+1,j)*x(j+1) + ... + A(N,j)*x(N)`, summed in row order from zero, lives in `STRIP` while its column is in the strip, and is added once every row has passed the strip.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} sa1 - stride of the first dimension of `A`
* @param {integer} sa2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
*/
function rowsLower( N, alpha, A, sa1, sa2, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let a0, a1, a2, a3, c0, c1, c2, c3, x0, x1, x2, x3, t0, t1, t2, t3, tj;
	let v0, v1, v2, v3, ia, ix, iy, jx, j0, j1, m4, n4, i, j, k;

	for ( j0 = 0; j0 < N; j0 += NS ) {
		j1 = Math.min( j0 + NS, N );
		STRIP.fill( 0.0, 0, j1 - j0 );
		ix = offsetX + ( j0 * strideX );
		iy = offsetY + ( j0 * strideY );

		// Rows of the strip, four per pass: the columns of the strip left of the diagonal, then the 4x4 diagonal corner row by row:
		m4 = j1 - ( ( j1 - j0 ) % 4 );
		for ( i = j0; i < m4; i += 4 ) {
			x0 = x[ ix ];
			x1 = x[ ix + strideX ];
			x2 = x[ ix + ( 2 * strideX ) ];
			x3 = x[ ix + ( 3 * strideX ) ];
			c0 = y[ iy ];
			c1 = y[ iy + strideY ];
			c2 = y[ iy + ( 2 * strideY ) ];
			c3 = y[ iy + ( 3 * strideY ) ];
			a0 = offsetA + ( i * sa1 ) + ( j0 * sa2 );
			a1 = a0 + sa1;
			a2 = a1 + sa1;
			a3 = a2 + sa1;
			jx = offsetX + ( j0 * strideX );
			for ( k = 0; k < i - j0; k++ ) {
				tj = alpha * x[ jx ];
				v0 = A[ a0 ];
				v1 = A[ a1 ];
				v2 = A[ a2 ];
				v3 = A[ a3 ];
				c0 += tj * v0;
				c1 += tj * v1;
				c2 += tj * v2;
				c3 += tj * v3;
				STRIP[ k ] = STRIP[ k ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
				a0 += sa2;
				a1 += sa2;
				a2 += sa2;
				a3 += sa2;
				jx += strideX;
			}
			// Pointers a0..a3 sit at column i of each row:
			t0 = alpha * x0;
			t1 = alpha * x1;
			t2 = alpha * x2;
			t3 = alpha * x3;
			c0 += t0 * A[ a0 ];
			v0 = A[ a1 ];
			c1 += t0 * v0;
			STRIP[ k ] += v0 * x1;
			c1 += t1 * A[ a1 + sa2 ];
			v0 = A[ a2 ];
			v1 = A[ a2 + sa2 ];
			c2 += t0 * v0;
			c2 += t1 * v1;
			STRIP[ k ] += v0 * x2;
			STRIP[ k + 1 ] += v1 * x2;
			c2 += t2 * A[ a2 + ( 2 * sa2 ) ];
			v0 = A[ a3 ];
			v1 = A[ a3 + sa2 ];
			v2 = A[ a3 + ( 2 * sa2 ) ];
			c3 += t0 * v0;
			c3 += t1 * v1;
			c3 += t2 * v2;
			STRIP[ k ] += v0 * x3;
			STRIP[ k + 1 ] += v1 * x3;
			STRIP[ k + 2 ] += v2 * x3;
			c3 += t3 * A[ a3 + ( 3 * sa2 ) ];
			y[ iy ] = c0;
			y[ iy + strideY ] = c1;
			y[ iy + ( 2 * strideY ) ] = c2;
			y[ iy + ( 3 * strideY ) ] = c3;
			ix += 4 * strideX;
			iy += 4 * strideY;
		}
		// Remaining rows of the last strip, one at a time:
		for ( ; i < j1; i++ ) {
			x0 = x[ ix ];
			c0 = y[ iy ];
			ia = offsetA + ( i * sa1 ) + ( j0 * sa2 );
			jx = offsetX + ( j0 * strideX );
			for ( j = j0; j < i; j++ ) {
				c0 += ( alpha * x[ jx ] ) * A[ ia ];
				STRIP[ j - j0 ] += A[ ia ] * x0;
				ia += sa2;
				jx += strideX;
			}
			y[ iy ] = c0 + ( ( alpha * x0 ) * A[ ia ] );
			ix += strideX;
			iy += strideY;
		}
		// Rows below the strip, four per pass: continue their chains with the strip's columns:
		n4 = N - ( ( N - j1 ) % 4 );
		for ( ; i < n4; i += 4 ) {
			x0 = x[ ix ];
			x1 = x[ ix + strideX ];
			x2 = x[ ix + ( 2 * strideX ) ];
			x3 = x[ ix + ( 3 * strideX ) ];
			c0 = y[ iy ];
			c1 = y[ iy + strideY ];
			c2 = y[ iy + ( 2 * strideY ) ];
			c3 = y[ iy + ( 3 * strideY ) ];
			a0 = offsetA + ( i * sa1 ) + ( j0 * sa2 );
			a1 = a0 + sa1;
			a2 = a1 + sa1;
			a3 = a2 + sa1;
			jx = offsetX + ( j0 * strideX );
			for ( k = 0; k < j1 - j0; k++ ) {
				tj = alpha * x[ jx ];
				v0 = A[ a0 ];
				v1 = A[ a1 ];
				v2 = A[ a2 ];
				v3 = A[ a3 ];
				c0 += tj * v0;
				c1 += tj * v1;
				c2 += tj * v2;
				c3 += tj * v3;
				STRIP[ k ] = STRIP[ k ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
				a0 += sa2;
				a1 += sa2;
				a2 += sa2;
				a3 += sa2;
				jx += strideX;
			}
			y[ iy ] = c0;
			y[ iy + strideY ] = c1;
			y[ iy + ( 2 * strideY ) ] = c2;
			y[ iy + ( 3 * strideY ) ] = c3;
			ix += 4 * strideX;
			iy += 4 * strideY;
		}
		for ( ; i < N; i++ ) {
			x0 = x[ ix ];
			c0 = y[ iy ];
			ia = offsetA + ( i * sa1 ) + ( j0 * sa2 );
			jx = offsetX + ( j0 * strideX );
			for ( k = 0; k < j1 - j0; k++ ) {
				c0 += ( alpha * x[ jx ] ) * A[ ia ];
				STRIP[ k ] += A[ ia ] * x0;
				ia += sa2;
				jx += strideX;
			}
			y[ iy ] = c0;
			ix += strideX;
			iy += strideY;
		}
		// Every row has passed the strip: finish its elements of y with alpha times their column sums:
		iy = offsetY + ( j0 * strideY );
		for ( k = 0; k < j1 - j0; k++ ) {
			y[ iy ] += alpha * STRIP[ k ];
			iy += strideY;
		}
	}
}


// MAIN //

/**
* Performs the matrix-vector operation y := α·A·x + β·y.
*
* ## Method
*
* The kernel keeps the reference's order of operations for every element of
* y. With `t(j) = alpha*x(j)`:
*
* -   **upper**: `y(i) = ((y(i) + t(i)*A(i,i)) + alpha*s(i)) + t(i+1)*A(i,i+1) + ... + t(N)*A(i,N)`,
*     with `s(i) = A(1,i)*x(1) + ... + A(i-1,i)*x(i-1)` summed from zero;
* -   **lower**: `y(i) = ((y(i) + t(1)*A(i,1)) + ... + t(i)*A(i,i)) + alpha*s(i)`,
*     with `s(i) = A(i+1,i)*x(i+1) + ... + A(N,i)*x(N)` summed from zero.
*
* When A's columns have the smaller stride (and for orders below 128), it
* walks the stored triangle down four columns per pass: a fused four-column
* sweep over the rectangular part (four register accumulators for the column
* sums, the four column terms added to y left to right), scalar code for the
* 4x4 diagonal corner, and a scalar remainder for the trailing `N % 4`
* columns. Otherwise it walks four rows per pass along A's rows, one strip of
* up to 512 columns at a time, keeping the strip's column sums in a fixed
* module-level buffer and carrying each element of y from strip to strip.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangular part of A is stored (`'upper'` or `'lower'`)
* @param {NonNegativeInteger} N - order of the matrix A
* @param {number} alpha - scalar multiplier for A*x
* @param {Float64Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {number} beta - scalar multiplier for y
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
* @returns {Float64Array} `y`
*/
function dsymv( uplo, N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let rows;
	let iy;
	let i;

	// Quick return if possible:
	if ( N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return y;
	}

	// First form y := beta * y:
	if ( beta !== 1.0 ) {
		iy = offsetY;
		if ( beta === 0.0 ) {
			for ( i = 0; i < N; i++ ) {
				y[ iy ] = 0.0;
				iy += strideY;
			}
		} else {
			for ( i = 0; i < N; i++ ) {
				y[ iy ] *= beta;
				iy += strideY;
			}
		}
	}
	if ( alpha === 0.0 ) {
		return y;
	}
	rows = ( N >= ROW_MIN && Math.abs( strideA2 ) < Math.abs( strideA1 ) );
	if ( uplo === 'upper' ) {
		if ( rows ) {
			rowsUpper( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
		} else {
			columnsUpper( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
		}
	} else if ( rows ) {
		rowsLower( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
	} else {
		columnsLower( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
	}
	return y;
}


// EXPORTS //

export default dsymv;
