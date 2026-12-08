/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function */

// FUNCTIONS //

/**
* Applies columns `j` to `j+3` of an upper triangular `B` one at a time, in reference order: a column whose `x` entry is zero is skipped (no product with the diagonal, no update).
*
* @private
* @param {boolean} nounit - whether the diagonal is stored (non-unit)
* @param {NonNegativeInteger} j - first column
* @param {Float64Array} A - matrix
* @param {integer} sb1 - stride of the first dimension of `B`
* @param {integer} sb2 - stride of the second dimension of `B`
* @param {integer} sd - stride along the diagonal
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} x - vector
* @param {integer} sx - stride for x
* @param {NonNegativeInteger} offsetX - starting index for x
*/
function upperColumns( nounit, j, A, sb1, sb2, sd, offsetA, x, sx, offsetX ) {
	let temp, ia, ix, i, k;
	let jx = offsetX + ( j * sx );
	for ( k = j; k < j + 4; k++ ) {
		temp = x[ jx ];
		if ( temp !== 0.0 ) {
			ia = offsetA + ( k * sb2 );
			ix = offsetX;
			for ( i = 0; i < k; i++ ) {
				x[ ix ] += temp * A[ ia ];
				ia += sb1;
				ix += sx;
			}
			if ( nounit ) {
				x[ jx ] *= A[ offsetA + ( k * sd ) ];
			}
		}
		jx += sx;
	}
}

/**
* Applies columns `j+3` down to `j` of a lower triangular `B` one at a time, in reference order: a column whose `x` entry is zero is skipped (no product with the diagonal, no update).
*
* @private
* @param {boolean} nounit - whether the diagonal is stored (non-unit)
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} j - first column
* @param {Float64Array} A - matrix
* @param {integer} sb1 - stride of the first dimension of `B`
* @param {integer} sb2 - stride of the second dimension of `B`
* @param {integer} sd - stride along the diagonal
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} x - vector
* @param {integer} sx - stride for x
* @param {NonNegativeInteger} offsetX - starting index for x
*/
function lowerColumns( nounit, N, j, A, sb1, sb2, sd, offsetA, x, sx, offsetX ) {
	let temp, ia, ix, i, k;
	let jx = offsetX + ( ( j + 3 ) * sx );
	for ( k = j + 3; k >= j; k-- ) {
		temp = x[ jx ];
		if ( temp !== 0.0 ) {
			ia = offsetA + ( ( k + 1 ) * sb1 ) + ( k * sb2 );
			ix = jx + sx;
			for ( i = k + 1; i < N; i++ ) {
				x[ ix ] += temp * A[ ia ];
				ia += sb1;
				ix += sx;
			}
			if ( nounit ) {
				x[ jx ] *= A[ offsetA + ( k * sd ) ];
			}
		}
		jx -= sx;
	}
}


// MAIN //

/**
* Performs one of the matrix-vector operations x := A·x, or x := Aᵀ·x.
*
* ## Method
*
* The transpose is folded into the logical strides: `B = op(A)` has strides
* `(sb1, sb2)` equal to `(strideA1, strideA2)` (no-transpose) or swapped
* (transpose), and transposition flips which triangle `B` occupies. This
* collapses the four `(uplo, trans)` cases into two (`B` upper or lower).
* Each triangle is then computed in whichever of two four-wide blocked forms
* walks `B`'s smaller-stride dimension in the inner loop:
*
* -   **dot form** (four rows of `B` per pass, four accumulators) when `B`'s
*     second dimension has the smaller stride;
* -   **axpy form** (four columns of `B` per pass, one fused update of `x`)
*     otherwise.
*
* Per block, the 4x4 triangular diagonal corner is handled by scalar code and
* the remaining dense rectangle by the four-wide loop. Rows (dot form) are
* processed toward the triangle's empty side and columns (axpy form) away
* from it, so every `x` value is read before it is overwritten — the same
* dataflow as the reference. Both forms reorder summation, so the kernel is
* verified at a backward-error tolerance against the reference variant (see
* `bench/dtrmv-opt/`).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} x - vector
* @param {integer} strideX - stride for x
* @param {NonNegativeInteger} offsetX - starting index for x
* @returns {Float64Array} `x`
*/
function dtrmv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX ) {
	let upper, temp, sb1, sb2, id0, id1, id2, id3, x0, x1, x2, x3, s0, s1, s2;
	let s3, a0, a1, a2, a3, ia, ix, jx, xv, i, j;

	if ( N <= 0 ) {
		return x;
	}

	const nounit = ( diag === 'non-unit' );

	// Fold the transpose into the logical strides: B = op(A) with strides (sb1, sb2). Transposition flips which triangle B occupies:
	if ( trans === 'no-transpose' ) {
		sb1 = strideA1;
		sb2 = strideA2;
		upper = ( uplo === 'upper' );
	} else {
		sb1 = strideA2;
		sb2 = strideA1;
		upper = ( uplo === 'lower' );
	}
	const sd = sb1 + sb2;
	const sx = strideX;

	// Without a transpose the reference skips column j of A when x[j] is zero: no product with the diagonal, no update with the column, so an Inf or NaN there never reaches x and a -0 in x stays -0. The axpy form skips such columns as the reference does. The dot form cannot see them in its sums; skipping changes a sum only when it is zero or NaN (0 times an Inf or NaN), so a block whose sums include one is done instead one row at a time with the skips:
	const skip = ( trans === 'no-transpose' );

	if ( upper ) {
		// Form x := B*x, B upper triangular: x[i] depends on original x[j], j >= i, so process rows/columns in ascending order...
		if ( Math.abs( sb2 ) <= Math.abs( sb1 ) ) {
			// Dot form: rows in blocks of four, scalar 4x4 corner plus dense rectangle to the right...
			jx = offsetX;
			for ( i = 0; i + 3 < N; i += 4 ) {
				x0 = x[ jx ];
				x1 = x[ jx + sx ];
				x2 = x[ jx + ( 2 * sx ) ];
				x3 = x[ jx + ( 3 * sx ) ];
				id0 = offsetA + ( i * sd );
				id1 = id0 + sd;
				id2 = id1 + sd;
				id3 = id2 + sd;
				if ( nounit ) {
					s0 = A[ id0 ] * x0;
					s1 = A[ id1 ] * x1;
					s2 = A[ id2 ] * x2;
					s3 = A[ id3 ] * x3;
				} else {
					s0 = x0;
					s1 = x1;
					s2 = x2;
					s3 = x3;
				}
				s0 = s0 + ( A[ id0 + sb2 ] * x1 ) + ( A[ id0 + ( 2 * sb2 ) ] * x2 ) + ( A[ id0 + ( 3 * sb2 ) ] * x3 ); // PROTO: left to right
				s1 = s1 + ( A[ id1 + sb2 ] * x2 ) + ( A[ id1 + ( 2 * sb2 ) ] * x3 ); // PROTO
				s2 += A[ id2 + sb2 ] * x3;
				a0 = id0 + ( 4 * sb2 );
				a1 = a0 + sb1;
				a2 = a1 + sb1;
				a3 = a2 + sb1;
				ix = jx + ( 4 * sx );
				for ( j = i + 4; j < N; j++ ) {
					xv = x[ ix ];
					s0 += A[ a0 ] * xv;
					s1 += A[ a1 ] * xv;
					s2 += A[ a2 ] * xv;
					s3 += A[ a3 ] * xv;
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
					ix += sx;
				}
				if ( skip && !( Math.abs( s0 * s1 * s2 * s3 ) > 0.0 ) ) {
					break;
				}
				x[ jx ] = s0;
				x[ jx + sx ] = s1;
				x[ jx + ( 2 * sx ) ] = s2;
				x[ jx + ( 3 * sx ) ] = s3;
				jx += 4 * sx;
			}
			// Remaining rows one at a time, in reference order with its skips...
			for ( ; i < N; i++ ) {
				temp = x[ jx ];
				if ( nounit && ( !skip || temp !== 0.0 ) ) {
					temp *= A[ offsetA + ( i * sd ) ];
				}
				ia = offsetA + ( i * sd ) + sb2;
				ix = jx + sx;
				for ( j = i + 1; j < N; j++ ) {
					xv = x[ ix ];
					if ( !skip || xv !== 0.0 ) {
						temp += A[ ia ] * xv;
					}
					ia += sb2;
					ix += sx;
				}
				x[ jx ] = temp;
				jx += sx;
			}
			return x;
		}
		// Axpy form: columns in blocks of four, dense rectangle above the 4x4 corner...
		for ( j = 0; j + 3 < N; j += 4 ) {
			jx = offsetX + ( j * sx );
			x0 = x[ jx ];
			x1 = x[ jx + sx ];
			x2 = x[ jx + ( 2 * sx ) ];
			x3 = x[ jx + ( 3 * sx ) ];
			if ( skip && ( x0 === 0.0 || x1 === 0.0 || x2 === 0.0 || x3 === 0.0 ) ) {
				upperColumns( nounit, j, A, sb1, sb2, sd, offsetA, x, sx, offsetX );
				continue;
			}
			a0 = offsetA + ( j * sb2 );
			a1 = a0 + sb2;
			a2 = a1 + sb2;
			a3 = a2 + sb2;
			ix = offsetX;
			for ( i = 0; i < j; i++ ) {
				x[ ix ] = x[ ix ] + ( x0 * A[ a0 ] ) + ( x1 * A[ a1 ] ) + ( x2 * A[ a2 ] ) + ( x3 * A[ a3 ] ); // PROTO: columns in order
				a0 += sb1;
				a1 += sb1;
				a2 += sb1;
				a3 += sb1;
				ix += sx;
			}
			id0 = offsetA + ( j * sd );
			id1 = id0 + sd;
			id2 = id1 + sd;
			id3 = id2 + sd;
			s0 = ( ( nounit ) ? A[ id0 ] * x0 : x0 ) + ( A[ id0 + sb2 ] * x1 ) + ( A[ id0 + ( 2 * sb2 ) ] * x2 ) + ( A[ id0 + ( 3 * sb2 ) ] * x3 );
			s1 = ( ( nounit ) ? A[ id1 ] * x1 : x1 ) + ( A[ id1 + sb2 ] * x2 ) + ( A[ id1 + ( 2 * sb2 ) ] * x3 );
			s2 = ( ( nounit ) ? A[ id2 ] * x2 : x2 ) + ( A[ id2 + sb2 ] * x3 );
			s3 = ( nounit ) ? A[ id3 ] * x3 : x3;
			x[ jx ] = s0;
			x[ jx + sx ] = s1;
			x[ jx + ( 2 * sx ) ] = s2;
			x[ jx + ( 3 * sx ) ] = s3;
		}
		jx = offsetX + ( j * sx );
		for ( ; j < N; j++ ) {
			if ( !skip || x[ jx ] !== 0.0 ) {
				temp = x[ jx ];
				ia = offsetA + ( j * sb2 );
				ix = offsetX;
				for ( i = 0; i < j; i++ ) {
					x[ ix ] += temp * A[ ia ];
					ia += sb1;
					ix += sx;
				}
				if ( nounit ) {
					x[ jx ] *= A[ offsetA + ( j * sd ) ];
				}
			}
			jx += sx;
		}
		return x;
	}
	// Form x := B*x, B lower triangular: x[i] depends on original x[j], j <= i, so process rows/columns in descending order...
	if ( Math.abs( sb2 ) <= Math.abs( sb1 ) ) {
		// Dot form: rows in blocks of four, scalar 4x4 corner plus dense rectangle to the left...
		jx = offsetX + ( ( N - 4 ) * sx );
		for ( i = N - 4; i >= 0; i -= 4 ) {
			x0 = x[ jx ];
			x1 = x[ jx + sx ];
			x2 = x[ jx + ( 2 * sx ) ];
			x3 = x[ jx + ( 3 * sx ) ];
			id0 = offsetA + ( i * sd );
			id1 = id0 + sd;
			id2 = id1 + sd;
			id3 = id2 + sd;
			if ( nounit ) {
				s0 = A[ id0 ] * x0;
				s1 = A[ id1 ] * x1;
				s2 = A[ id2 ] * x2;
				s3 = A[ id3 ] * x3;
			} else {
				s0 = x0;
				s1 = x1;
				s2 = x2;
				s3 = x3;
			}
			s1 += A[ id1 - sb2 ] * x0;
			s2 = s2 + ( A[ id2 - sb2 ] * x1 ) + ( A[ id2 - ( 2 * sb2 ) ] * x0 ); // PROTO: descending
			s3 = s3 + ( A[ id3 - sb2 ] * x2 ) + ( A[ id3 - ( 2 * sb2 ) ] * x1 ) + ( A[ id3 - ( 3 * sb2 ) ] * x0 ); // PROTO: descending
			// PROTO: the rectangle left of the corner runs j = i-1 down to 0, as the reference does
			a0 = offsetA + ( i * sb1 ) + ( ( i - 1 ) * sb2 );
			a1 = a0 + sb1;
			a2 = a1 + sb1;
			a3 = a2 + sb1;
			ix = offsetX + ( ( i - 1 ) * sx );
			for ( j = i - 1; j >= 0; j-- ) {
				xv = x[ ix ];
				s0 += A[ a0 ] * xv;
				s1 += A[ a1 ] * xv;
				s2 += A[ a2 ] * xv;
				s3 += A[ a3 ] * xv;
				a0 -= sb2;
				a1 -= sb2;
				a2 -= sb2;
				a3 -= sb2;
				ix -= sx;
			}
			if ( skip && !( Math.abs( s0 * s1 * s2 * s3 ) > 0.0 ) ) {
				break;
			}
			x[ jx ] = s0;
			x[ jx + sx ] = s1;
			x[ jx + ( 2 * sx ) ] = s2;
			x[ jx + ( 3 * sx ) ] = s3;
			jx -= 4 * sx;
		}
		// Remaining rows one at a time, in reference order with its skips...
		jx = offsetX + ( ( i + 3 ) * sx );
		for ( i += 3; i >= 0; i-- ) {
			temp = x[ jx ];
			if ( nounit && ( !skip || temp !== 0.0 ) ) {
				temp *= A[ offsetA + ( i * sd ) ];
			}
			ia = offsetA + ( i * sd ) - sb2;
			ix = jx - sx;
			for ( j = i - 1; j >= 0; j-- ) {
				xv = x[ ix ];
				if ( !skip || xv !== 0.0 ) {
					temp += A[ ia ] * xv;
				}
				ia -= sb2;
				ix -= sx;
			}
			x[ jx ] = temp;
			jx -= sx;
		}
		return x;
	}
	// Axpy form: columns in blocks of four, dense rectangle below the 4x4 corner...
	for ( j = N - 4; j >= 0; j -= 4 ) {
		jx = offsetX + ( j * sx );
		x0 = x[ jx ];
		x1 = x[ jx + sx ];
		x2 = x[ jx + ( 2 * sx ) ];
		x3 = x[ jx + ( 3 * sx ) ];
		if ( skip && ( x0 === 0.0 || x1 === 0.0 || x2 === 0.0 || x3 === 0.0 ) ) {
			lowerColumns( nounit, N, j, A, sb1, sb2, sd, offsetA, x, sx, offsetX );
			continue;
		}
		a0 = offsetA + ( ( j + 4 ) * sb1 ) + ( j * sb2 );
		a1 = a0 + sb2;
		a2 = a1 + sb2;
		a3 = a2 + sb2;
		ix = jx + ( 4 * sx );
		for ( i = j + 4; i < N; i++ ) {
			x[ ix ] = x[ ix ] + ( x3 * A[ a3 ] ) + ( x2 * A[ a2 ] ) + ( x1 * A[ a1 ] ) + ( x0 * A[ a0 ] ); // PROTO: columns descending
			a0 += sb1;
			a1 += sb1;
			a2 += sb1;
			a3 += sb1;
			ix += sx;
		}
		id0 = offsetA + ( j * sd );
		id1 = id0 + sd;
		id2 = id1 + sd;
		id3 = id2 + sd;
		s0 = ( nounit ) ? A[ id0 ] * x0 : x0;
		s1 = ( ( nounit ) ? A[ id1 ] * x1 : x1 ) + ( A[ id1 - sb2 ] * x0 );
		s2 = ( ( nounit ) ? A[ id2 ] * x2 : x2 ) + ( A[ id2 - sb2 ] * x1 ) + ( A[ id2 - ( 2 * sb2 ) ] * x0 ); // PROTO
		s3 = ( ( nounit ) ? A[ id3 ] * x3 : x3 ) + ( A[ id3 - sb2 ] * x2 ) + ( A[ id3 - ( 2 * sb2 ) ] * x1 ) + ( A[ id3 - ( 3 * sb2 ) ] * x0 ); // PROTO
		x[ jx ] = s0;
		x[ jx + sx ] = s1;
		x[ jx + ( 2 * sx ) ] = s2;
		x[ jx + ( 3 * sx ) ] = s3;
	}
	jx = offsetX + ( ( ( N % 4 ) - 1 ) * sx );
	for ( j = ( N % 4 ) - 1; j >= 0; j-- ) {
		if ( !skip || x[ jx ] !== 0.0 ) {
			temp = x[ jx ];
			ia = offsetA + ( ( j + 1 ) * sb1 ) + ( j * sb2 );
			ix = jx + sx;
			for ( i = j + 1; i < N; i++ ) {
				x[ ix ] += temp * A[ ia ];
				ia += sb1;
				ix += sx;
			}
			if ( nounit ) {
				x[ jx ] *= A[ offsetA + ( j * sd ) ];
			}
		}
		jx -= sx;
	}
	return x;
}


// EXPORTS //

export default dtrmv;
