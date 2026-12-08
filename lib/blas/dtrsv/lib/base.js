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
* Solves the upper triangular 4x4 corner of a block with the reference's skips: an unknown that is zero before its division is neither divided nor used in the rest of the corner.
*
* @private
* @param {boolean} nounit - whether the diagonal is stored (non-unit)
* @param {Float64Array} A - matrix
* @param {integer} id0 - index of the corner's first diagonal entry
* @param {integer} sd - stride along the diagonal
* @param {integer} sb2 - stride of the second dimension of op(A)
* @param {Float64Array} x - right-hand side, overwritten with the four unknowns
* @param {integer} jx - index of the corner's first unknown
* @param {integer} sx - stride of x
* @param {number} s0 - right-hand side of row 0, already reduced by the columns outside the corner
* @param {number} s1 - right-hand side of row 1, already reduced by the columns outside the corner
* @param {number} s2 - right-hand side of row 2, already reduced by the columns outside the corner
* @param {number} s3 - right-hand side of row 3, already reduced by the columns outside the corner
* @returns {integer} the unknowns used, unknown k as bit k
*/
function upperCorner( nounit, A, id0, sd, sb2, x, jx, sx, s0, s1, s2, s3 ) {
	let x0, x1, x2, x3, n0, n1, n2, n3;
	const id1 = id0 + sd;
	const id2 = id1 + sd;
	const id3 = id2 + sd;
	// s0..s3 are the reduced right-hand sides; the corner's columns are folded last first, as the reference does...
	x3 = s3;
	n3 = ( x3 !== 0.0 );
	if ( nounit && n3 ) {
		x3 /= A[ id3 ];
	}
	x2 = s2;
	if ( n3 ) {
		x2 -= A[ id2 + sb2 ] * x3;
	}
	n2 = ( x2 !== 0.0 );
	if ( nounit && n2 ) {
		x2 /= A[ id2 ];
	}
	x1 = s1;
	if ( n3 ) {
		x1 -= A[ id1 + ( 2 * sb2 ) ] * x3;
	}
	if ( n2 ) {
		x1 -= A[ id1 + sb2 ] * x2;
	}
	n1 = ( x1 !== 0.0 );
	if ( nounit && n1 ) {
		x1 /= A[ id1 ];
	}
	x0 = s0;
	if ( n3 ) {
		x0 -= A[ id0 + ( 3 * sb2 ) ] * x3;
	}
	if ( n2 ) {
		x0 -= A[ id0 + ( 2 * sb2 ) ] * x2;
	}
	if ( n1 ) {
		x0 -= A[ id0 + sb2 ] * x1;
	}
	n0 = ( x0 !== 0.0 );
	if ( nounit && n0 ) {
		x0 /= A[ id0 ];
	}
	x[ jx ] = x0;
	x[ jx + sx ] = x1;
	x[ jx + ( 2 * sx ) ] = x2;
	x[ jx + ( 3 * sx ) ] = x3;
	return ( ( n0 ) ? 1 : 0 ) + ( ( n1 ) ? 2 : 0 ) + ( ( n2 ) ? 4 : 0 ) + ( ( n3 ) ? 8 : 0 );
}

/**
* Solves the lower triangular 4x4 corner of a block with the reference's skips: an unknown that is zero before its division is neither divided nor used in the rest of the corner.
*
* @private
* @param {boolean} nounit - whether the diagonal is stored (non-unit)
* @param {Float64Array} A - matrix
* @param {integer} id0 - index of the corner's first diagonal entry
* @param {integer} sd - stride along the diagonal
* @param {integer} sb2 - stride of the second dimension of op(A)
* @param {Float64Array} x - right-hand side, overwritten with the four unknowns
* @param {integer} jx - index of the corner's first unknown
* @param {integer} sx - stride of x
* @param {number} s0 - right-hand side of row 0, already reduced by the columns outside the corner
* @param {number} s1 - right-hand side of row 1, already reduced by the columns outside the corner
* @param {number} s2 - right-hand side of row 2, already reduced by the columns outside the corner
* @param {number} s3 - right-hand side of row 3, already reduced by the columns outside the corner
* @returns {integer} the unknowns used, unknown k as bit k
*/
function lowerCorner( nounit, A, id0, sd, sb2, x, jx, sx, s0, s1, s2, s3 ) {
	let x0, x1, x2, x3, n0, n1, n2, n3;
	const id1 = id0 + sd;
	const id2 = id1 + sd;
	const id3 = id2 + sd;
	x0 = s0;
	n0 = ( x0 !== 0.0 );
	if ( nounit && n0 ) {
		x0 /= A[ id0 ];
	}
	x1 = s1;
	if ( n0 ) {
		x1 -= A[ id1 - sb2 ] * x0;
	}
	n1 = ( x1 !== 0.0 );
	if ( nounit && n1 ) {
		x1 /= A[ id1 ];
	}
	x2 = s2;
	if ( n0 ) {
		x2 -= A[ id2 - ( 2 * sb2 ) ] * x0;
	}
	if ( n1 ) {
		x2 -= A[ id2 - sb2 ] * x1;
	}
	n2 = ( x2 !== 0.0 );
	if ( nounit && n2 ) {
		x2 /= A[ id2 ];
	}
	x3 = s3;
	if ( n0 ) {
		x3 -= A[ id3 - ( 3 * sb2 ) ] * x0;
	}
	if ( n1 ) {
		x3 -= A[ id3 - ( 2 * sb2 ) ] * x1;
	}
	if ( n2 ) {
		x3 -= A[ id3 - sb2 ] * x2;
	}
	n3 = ( x3 !== 0.0 );
	if ( nounit && n3 ) {
		x3 /= A[ id3 ];
	}
	x[ jx ] = x0;
	x[ jx + sx ] = x1;
	x[ jx + ( 2 * sx ) ] = x2;
	x[ jx + ( 3 * sx ) ] = x3;
	return ( ( n0 ) ? 1 : 0 ) + ( ( n1 ) ? 2 : 0 ) + ( ( n2 ) ? 4 : 0 ) + ( ( n3 ) ? 8 : 0 );
}


// MAIN //

/**
* Solves one of the systems of equations A·x = b, or Aᵀ·x = b.
*
* ## Method
*
* The transpose is folded into the logical strides: `B = op(A)` has strides
* `(sb1, sb2)` equal to `(strideA1, strideA2)` (no-transpose) or swapped
* (transpose), and transposition flips which triangle `B` occupies. This
* collapses the four `(uplo, trans)` cases into two substitutions (backward
* for `B` upper, forward for `B` lower). Each is blocked four wide: the 4x4
* triangular diagonal corner is solved by scalar code in reference order,
* and the dense rectangle coupling it to the rest of the right-hand side is
* handled by whichever four-wide form walks `B`'s smaller-stride dimension
* in the inner loop:
*
* -   **dot form** (four rows of `B` per pass, four accumulators folding
*     already-solved values into the block's right-hand side) when `B`'s
*     second dimension has the smaller stride;
* -   **axpy form** (four columns of `B` per pass, one update per row
*     subtracting the four just-solved values' products in turn)
*     otherwise.
*
* Every unknown is computed in the reference's order: its right-hand side
* minus the products taken one at a time (columns descending for `B` upper,
* ascending for `B` lower), then divided by the diagonal, so the results
* match the reference bit for bit.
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
* @param {Float64Array} x - input/output vector (b on entry, x on exit)
* @param {integer} strideX - stride for x
* @param {NonNegativeInteger} offsetX - starting index for x
* @returns {Float64Array} `x`
*/
function dtrsv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX ) {
	let upper, temp, sb1, sb2, id0, id1, id2, id3, x0, x1, x2, x3, s0, s1, s2;
	let s3, a0, a1, a2, a3, ia, ix, jx, xv, m, zero, z, i, j;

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

	// Without a transpose the reference skips column j of A when x[j] is zero as it is reached: no division by the diagonal, no update with the column. Each 4x4 corner is solved without skips and, if an unknown reached zero there (z), again with them (nk: unknown k is used). zero records whether any unknown so far was skipped; the dot form then leaves the zeros of x out of its sums:
	const skip = ( trans === 'no-transpose' );
	zero = false;

	if ( upper ) {
		// Solve B*x = b, B upper triangular: back substitution from the bottom...
		if ( Math.abs( sb2 ) <= Math.abs( sb1 ) ) {
			// Dot form: rows in blocks of four; fold already-solved x[j], j >= i+4, into the block right-hand side, then solve the 4x4 corner...
			jx = offsetX + ( ( N - 4 ) * sx );
			for ( i = N - 4; i >= 0; i -= 4 ) {
				// Start from the right-hand side and subtract, last column first, as the reference does...
				s0 = x[ jx ];
				s1 = x[ jx + sx ];
				s2 = x[ jx + ( 2 * sx ) ];
				s3 = x[ jx + ( 3 * sx ) ];
				id0 = offsetA + ( i * sd );
				id1 = id0 + sd;
				id2 = id1 + sd;
				id3 = id2 + sd;
				a0 = id0 + ( ( N - 1 - i ) * sb2 );
				a1 = a0 + sb1;
				a2 = a1 + sb1;
				a3 = a2 + sb1;
				ix = offsetX + ( ( N - 1 ) * sx );
				if ( zero ) {
					// A skipped unknown is zero; leave its products out, as the reference never forms them...
					for ( j = N - 1; j >= i + 4; j-- ) {
						xv = x[ ix ];
						if ( xv !== 0.0 ) {
							s0 -= A[ a0 ] * xv;
							s1 -= A[ a1 ] * xv;
							s2 -= A[ a2 ] * xv;
							s3 -= A[ a3 ] * xv;
						}
						a0 -= sb2;
						a1 -= sb2;
						a2 -= sb2;
						a3 -= sb2;
						ix -= sx;
					}
				} else {
					for ( j = N - 1; j >= i + 4; j-- ) {
						xv = x[ ix ];
						s0 -= A[ a0 ] * xv;
						s1 -= A[ a1 ] * xv;
						s2 -= A[ a2 ] * xv;
						s3 -= A[ a3 ] * xv;
						a0 -= sb2;
						a1 -= sb2;
						a2 -= sb2;
						a3 -= sb2;
						ix -= sx;
					}
				}
				x3 = s3;
				z = ( x3 === 0.0 );
				if ( nounit ) {
					x3 /= A[ id3 ];
				}
				x2 = s2 - ( A[ id2 + sb2 ] * x3 );
				if ( x2 === 0.0 ) {
					z = true;
				}
				if ( nounit ) {
					x2 /= A[ id2 ];
				}
				x1 = s1 - ( A[ id1 + ( 2 * sb2 ) ] * x3 ) - ( A[ id1 + sb2 ] * x2 );
				if ( x1 === 0.0 ) {
					z = true;
				}
				if ( nounit ) {
					x1 /= A[ id1 ];
				}
				x0 = s0 - ( A[ id0 + ( 3 * sb2 ) ] * x3 ) - ( A[ id0 + ( 2 * sb2 ) ] * x2 ) - ( A[ id0 + sb2 ] * x1 );
				if ( x0 === 0.0 ) {
					z = true;
				}
				if ( nounit ) {
					x0 /= A[ id0 ];
				}
				if ( skip && z ) {
					// An unknown reached zero: solve the corner again with the reference's skips (no division, no update with its column)...
					m = upperCorner( nounit, A, id0, sd, sb2, x, jx, sx, s0, s1, s2, s3 );
					zero = true;
				} else {
					x[ jx ] = x0;
					x[ jx + sx ] = x1;
					x[ jx + ( 2 * sx ) ] = x2;
					x[ jx + ( 3 * sx ) ] = x3;
				}
				jx -= 4 * sx;
			}
			jx = offsetX + ( ( ( N % 4 ) - 1 ) * sx );
			for ( i = ( N % 4 ) - 1; i >= 0; i-- ) {
				temp = x[ jx ];
				ia = offsetA + ( i * sb1 ) + ( ( N - 1 ) * sb2 );
				ix = offsetX + ( ( N - 1 ) * sx );
				if ( zero ) {
					for ( j = N - 1; j > i; j-- ) {
						xv = x[ ix ];
						if ( xv !== 0.0 ) {
							temp -= A[ ia ] * xv;
						}
						ia -= sb2;
						ix -= sx;
					}
				} else {
					for ( j = N - 1; j > i; j-- ) {
						temp -= A[ ia ] * x[ ix ];
						ia -= sb2;
						ix -= sx;
					}
				}
				if ( !skip || temp !== 0.0 ) {
					if ( nounit ) {
						temp /= A[ offsetA + ( i * sd ) ];
					}
				} else {
					zero = true;
				}
				x[ jx ] = temp;
				jx -= sx;
			}
			return x;
		}
		// Axpy form: columns in blocks of four; solve the 4x4 corner, then fold the four solved values into the right-hand side above it...
		m = 0; // the corner's skip mask, read only after a corner sets it
		jx = offsetX + ( ( N - 4 ) * sx );
		for ( j = N - 4; j >= 0; j -= 4 ) {
			id0 = offsetA + ( j * sd );
			id1 = id0 + sd;
			id2 = id1 + sd;
			id3 = id2 + sd;
			x3 = x[ jx + ( 3 * sx ) ];
			z = ( x3 === 0.0 );
			if ( nounit ) {
				x3 /= A[ id3 ];
			}
			x2 = x[ jx + ( 2 * sx ) ] - ( A[ id2 + sb2 ] * x3 );
			if ( x2 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x2 /= A[ id2 ];
			}
			x1 = x[ jx + sx ] - ( A[ id1 + ( 2 * sb2 ) ] * x3 ) - ( A[ id1 + sb2 ] * x2 );
			if ( x1 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x1 /= A[ id1 ];
			}
			x0 = x[ jx ] - ( A[ id0 + ( 3 * sb2 ) ] * x3 ) - ( A[ id0 + ( 2 * sb2 ) ] * x2 ) - ( A[ id0 + sb2 ] * x1 );
			if ( x0 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x0 /= A[ id0 ];
			}
			if ( skip && z ) {
				// An unknown reached zero: solve the corner again with the reference's skips (no division, no update with its column)...
				m = upperCorner( nounit, A, id0, sd, sb2, x, jx, sx, x[ jx ], x[ jx + sx ], x[ jx + ( 2 * sx ) ], x[ jx + ( 3 * sx ) ] );

				// x3, solved first, is the same both ways unless skipped (and then not used):
				x0 = x[ jx ];
				x1 = x[ jx + sx ];
				x2 = x[ jx + ( 2 * sx ) ];
			} else {
				x[ jx ] = x0;
				x[ jx + sx ] = x1;
				x[ jx + ( 2 * sx ) ] = x2;
				x[ jx + ( 3 * sx ) ] = x3;
			}
			a0 = offsetA + ( j * sb2 );
			a1 = a0 + sb2;
			a2 = a1 + sb2;
			a3 = a2 + sb2;
			ix = offsetX;
			if ( skip && z ) {
				// Fold in the unknowns that were not skipped, one column at a time, last first...
				for ( i = 0; i < j; i++ ) {
					temp = x[ ix ];
					if ( m & 8 ) {
						temp -= x3 * A[ a3 ];
					}
					if ( m & 4 ) {
						temp -= x2 * A[ a2 ];
					}
					if ( m & 2 ) {
						temp -= x1 * A[ a1 ];
					}
					if ( m & 1 ) {
						temp -= x0 * A[ a0 ];
					}
					x[ ix ] = temp;
					a0 += sb1;
					a1 += sb1;
					a2 += sb1;
					a3 += sb1;
					ix += sx;
				}
			} else {
				for ( i = 0; i < j; i++ ) {
					x[ ix ] = x[ ix ] - ( x3 * A[ a3 ] ) - ( x2 * A[ a2 ] ) - ( x1 * A[ a1 ] ) - ( x0 * A[ a0 ] );
					a0 += sb1;
					a1 += sb1;
					a2 += sb1;
					a3 += sb1;
					ix += sx;
				}
			}
			jx -= 4 * sx;
		}
		jx = offsetX + ( ( ( N % 4 ) - 1 ) * sx );
		for ( j = ( N % 4 ) - 1; j >= 0; j-- ) {
			if ( !skip || x[ jx ] !== 0.0 ) {
				if ( nounit ) {
					x[ jx ] /= A[ offsetA + ( j * sd ) ];
				}
				temp = x[ jx ];
				ia = offsetA + ( j * sb2 );
				ix = offsetX;
				for ( i = 0; i < j; i++ ) {
					x[ ix ] -= temp * A[ ia ];
					ia += sb1;
					ix += sx;
				}
			}
			jx -= sx;
		}
		return x;
	}
	// Solve B*x = b, B lower triangular: forward substitution from the top...
	if ( Math.abs( sb2 ) <= Math.abs( sb1 ) ) {
		// Dot form: rows in blocks of four; fold already-solved x[j], j < i, into the block right-hand side, then solve the 4x4 corner...
		jx = offsetX;
		for ( i = 0; i + 3 < N; i += 4 ) {
			// Start from the right-hand side and subtract, first column first, as the reference does...
			s0 = x[ jx ];
			s1 = x[ jx + sx ];
			s2 = x[ jx + ( 2 * sx ) ];
			s3 = x[ jx + ( 3 * sx ) ];
			a0 = offsetA + ( i * sb1 );
			a1 = a0 + sb1;
			a2 = a1 + sb1;
			a3 = a2 + sb1;
			ix = offsetX;
			if ( zero ) {
				// A skipped unknown is zero; leave its products out, as the reference never forms them...
				for ( j = 0; j < i; j++ ) {
					xv = x[ ix ];
					if ( xv !== 0.0 ) {
						s0 -= A[ a0 ] * xv;
						s1 -= A[ a1 ] * xv;
						s2 -= A[ a2 ] * xv;
						s3 -= A[ a3 ] * xv;
					}
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
					ix += sx;
				}
			} else {
				for ( j = 0; j < i; j++ ) {
					xv = x[ ix ];
					s0 -= A[ a0 ] * xv;
					s1 -= A[ a1 ] * xv;
					s2 -= A[ a2 ] * xv;
					s3 -= A[ a3 ] * xv;
					a0 += sb2;
					a1 += sb2;
					a2 += sb2;
					a3 += sb2;
					ix += sx;
				}
			}
			id0 = offsetA + ( i * sd );
			id1 = id0 + sd;
			id2 = id1 + sd;
			id3 = id2 + sd;
			x0 = s0;
			z = ( x0 === 0.0 );
			if ( nounit ) {
				x0 /= A[ id0 ];
			}
			x1 = s1 - ( A[ id1 - sb2 ] * x0 );
			if ( x1 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x1 /= A[ id1 ];
			}
			x2 = s2 - ( A[ id2 - ( 2 * sb2 ) ] * x0 ) - ( A[ id2 - sb2 ] * x1 );
			if ( x2 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x2 /= A[ id2 ];
			}
			x3 = s3 - ( A[ id3 - ( 3 * sb2 ) ] * x0 ) - ( A[ id3 - ( 2 * sb2 ) ] * x1 ) - ( A[ id3 - sb2 ] * x2 );
			if ( x3 === 0.0 ) {
				z = true;
			}
			if ( nounit ) {
				x3 /= A[ id3 ];
			}
			if ( skip && z ) {
				// An unknown reached zero: solve the corner again with the reference's skips (no division, no update with its column)...
				m = lowerCorner( nounit, A, id0, sd, sb2, x, jx, sx, s0, s1, s2, s3 );
				zero = true;
			} else {
				x[ jx ] = x0;
				x[ jx + sx ] = x1;
				x[ jx + ( 2 * sx ) ] = x2;
				x[ jx + ( 3 * sx ) ] = x3;
			}
			jx += 4 * sx;
		}
		for ( ; i < N; i++ ) {
			temp = x[ jx ];
			ia = offsetA + ( i * sb1 );
			ix = offsetX;
			if ( zero ) {
				for ( j = 0; j < i; j++ ) {
					xv = x[ ix ];
					if ( xv !== 0.0 ) {
						temp -= A[ ia ] * xv;
					}
					ia += sb2;
					ix += sx;
				}
			} else {
				for ( j = 0; j < i; j++ ) {
					temp -= A[ ia ] * x[ ix ];
					ia += sb2;
					ix += sx;
				}
			}
			if ( !skip || temp !== 0.0 ) {
				if ( nounit ) {
					temp /= A[ offsetA + ( i * sd ) ];
				}
			} else {
				zero = true;
			}
			x[ jx ] = temp;
			jx += sx;
		}
		return x;
	}
	// Axpy form: columns in blocks of four; solve the 4x4 corner, then fold the four solved values into the right-hand side below it...
	m = 0; // the corner's skip mask, read only after a corner sets it
	jx = offsetX;
	for ( j = 0; j + 3 < N; j += 4 ) {
		id0 = offsetA + ( j * sd );
		id1 = id0 + sd;
		id2 = id1 + sd;
		id3 = id2 + sd;
		x0 = x[ jx ];
		z = ( x0 === 0.0 );
		if ( nounit ) {
			x0 /= A[ id0 ];
		}
		x1 = x[ jx + sx ] - ( A[ id1 - sb2 ] * x0 );
		if ( x1 === 0.0 ) {
			z = true;
		}
		if ( nounit ) {
			x1 /= A[ id1 ];
		}
		x2 = x[ jx + ( 2 * sx ) ] - ( A[ id2 - ( 2 * sb2 ) ] * x0 ) - ( A[ id2 - sb2 ] * x1 );
		if ( x2 === 0.0 ) {
			z = true;
		}
		if ( nounit ) {
			x2 /= A[ id2 ];
		}
		x3 = x[ jx + ( 3 * sx ) ] - ( A[ id3 - ( 3 * sb2 ) ] * x0 ) - ( A[ id3 - ( 2 * sb2 ) ] * x1 ) - ( A[ id3 - sb2 ] * x2 );
		if ( x3 === 0.0 ) {
			z = true;
		}
		if ( nounit ) {
			x3 /= A[ id3 ];
		}
		if ( skip && z ) {
			// An unknown reached zero: solve the corner again with the reference's skips (no division, no update with its column)...
			m = lowerCorner( nounit, A, id0, sd, sb2, x, jx, sx, x[ jx ], x[ jx + sx ], x[ jx + ( 2 * sx ) ], x[ jx + ( 3 * sx ) ] );

			// x0, solved first, is the same both ways unless skipped (and then not used):
			x1 = x[ jx + sx ];
			x2 = x[ jx + ( 2 * sx ) ];
			x3 = x[ jx + ( 3 * sx ) ];
		} else {
			x[ jx ] = x0;
			x[ jx + sx ] = x1;
			x[ jx + ( 2 * sx ) ] = x2;
			x[ jx + ( 3 * sx ) ] = x3;
		}
		a0 = offsetA + ( ( j + 4 ) * sb1 ) + ( j * sb2 );
		a1 = a0 + sb2;
		a2 = a1 + sb2;
		a3 = a2 + sb2;
		ix = jx + ( 4 * sx );
		if ( skip && z ) {
			// Fold in the unknowns that were not skipped, one column at a time, first first...
			for ( i = j + 4; i < N; i++ ) {
				temp = x[ ix ];
				if ( m & 1 ) {
					temp -= x0 * A[ a0 ];
				}
				if ( m & 2 ) {
					temp -= x1 * A[ a1 ];
				}
				if ( m & 4 ) {
					temp -= x2 * A[ a2 ];
				}
				if ( m & 8 ) {
					temp -= x3 * A[ a3 ];
				}
				x[ ix ] = temp;
				a0 += sb1;
				a1 += sb1;
				a2 += sb1;
				a3 += sb1;
				ix += sx;
			}
		} else {
			for ( i = j + 4; i < N; i++ ) {
				x[ ix ] = x[ ix ] - ( x0 * A[ a0 ] ) - ( x1 * A[ a1 ] ) - ( x2 * A[ a2 ] ) - ( x3 * A[ a3 ] );
				a0 += sb1;
				a1 += sb1;
				a2 += sb1;
				a3 += sb1;
				ix += sx;
			}
		}
		jx += 4 * sx;
	}
	for ( ; j < N; j++ ) {
		if ( !skip || x[ jx ] !== 0.0 ) {
			if ( nounit ) {
				x[ jx ] /= A[ offsetA + ( j * sd ) ];
			}
			temp = x[ jx ];
			ia = offsetA + ( ( j + 1 ) * sb1 ) + ( j * sb2 );
			ix = jx + sx;
			for ( i = j + 1; i < N; i++ ) {
				x[ ix ] -= temp * A[ ia ];
				ia += sb1;
				ix += sx;
			}
		}
		jx += sx;
	}
	return x;
}


// EXPORTS //

export default dtrsv;
