/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-len, max-params, max-statements, max-lines-per-function */

// FUNCTIONS //

/**
* Scans the strict upper triangle of a triangular matrix, and its diagonal when `nounit`.
*
* ## Notes
*
* -   `T[i,k] = A[oa + i*ea1 + k*ea2]`, `k > i`, is the strict upper triangle of an `nr`-by-`nr` matrix (pass the
*     strides swapped for a lower triangle).
* -   Returns `2` when the scanned part may hold an Inf or NaN (sums of the entries along the contiguous direction
*     with four independent accumulators; a sum that overflows also answers `2`, which only costs the caller the
*     reference order). With `zeros`, it also sums reciprocals (`1/0` is infinite) and returns `1` when the strict
*     triangle may hold an exact zero. Otherwise returns `0`.
*
* @private
* @param {NonNegativeInteger} nr - order of the triangle
* @param {boolean} nounit - whether the diagonal is scanned
* @param {boolean} zeros - whether to look for zeros in the strict triangle
* @param {Float64Array} A - matrix
* @param {integer} ea1 - row stride of the triangle
* @param {integer} ea2 - column stride of the triangle
* @param {NonNegativeInteger} oa - index of the (0,0) entry
* @returns {integer} `2`, `1` or `0`
*/
function scanTriangle( nr, nounit, zeros, A, ea1, ea2, oa ) {
	let s0 = 0.0;
	let s1 = 0.0;
	let s2 = 0.0;
	let s3 = 0.0;
	let r0 = 0.0;
	let r1 = 0.0;
	let r2 = 0.0;
	let r3 = 0.0;
	let a0;
	let a1;
	let a2;
	let a3;
	let n0;
	let n1;
	let pa;
	let p0;
	let st;
	let i;
	let k;
	if ( nounit ) {
		for ( i = 0; i < nr; i++ ) {
			s0 += A[ oa + ( i * ( ea1 + ea2 ) ) ];
		}
	}
	// Walk the triangle along its contiguous direction: column k holds rows
	// [0, k) along ea1, row i holds columns (i, nr) along ea2.
	const bycol = ( Math.abs( ea1 ) <= Math.abs( ea2 ) );
	st = ( bycol ) ? ea1 : ea2;
	for ( k = 0; k < nr; k++ ) {
		if ( bycol ) {
			p0 = oa + ( k * ea2 );
			n0 = k;
		} else {
			p0 = oa + ( k * ea1 ) + ( ( k + 1 ) * ea2 );
			n0 = nr - k - 1;
		}
		pa = p0;
		if ( zeros ) {
			for ( n1 = 3; n1 < n0; n1 += 4 ) {
				a0 = A[ pa ];
				a1 = A[ pa + st ];
				a2 = A[ pa + ( 2 * st ) ];
				a3 = A[ pa + ( 3 * st ) ];
				s0 += a0;
				s1 += a1;
				s2 += a2;
				s3 += a3;
				r0 += 1.0 / a0;
				r1 += 1.0 / a1;
				r2 += 1.0 / a2;
				r3 += 1.0 / a3;
				pa += 4 * st;
			}
			for ( n1 -= 3; n1 < n0; n1++ ) {
				a0 = A[ pa ];
				s0 += a0;
				r0 += 1.0 / a0;
				pa += st;
			}
		} else {
			for ( n1 = 3; n1 < n0; n1 += 4 ) {
				s0 += A[ pa ];
				s1 += A[ pa + st ];
				s2 += A[ pa + ( 2 * st ) ];
				s3 += A[ pa + ( 3 * st ) ];
				pa += 4 * st;
			}
			for ( n1 -= 3; n1 < n0; n1++ ) {
				s0 += A[ pa ];
				pa += st;
			}
		}
	}
	s0 += s1 + s2 + s3;
	if ( s0 - s0 !== 0.0 ) {
		return 2;
	}
	r0 += r1 + r2 + r3;
	return ( r0 - r0 === 0.0 ) ? 0 : 1;
}

/**
* Returns whether a matrix holds an Inf or NaN.
*
* ## Notes
*
* -   Sums `0*x` over the entries along the contiguous direction with four independent accumulators: `0*x` is a zero
*     for a finite `x` and NaN for an Inf or NaN, so the sum is NaN exactly when one is present, whatever the order
*     (no overflow).
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} X - matrix
* @param {integer} sx1 - stride of the first dimension of X
* @param {integer} sx2 - stride of the second dimension of X
* @param {NonNegativeInteger} ox - index offset for X
* @returns {boolean} boolean
*/
function hasNonFinite( M, N, X, sx1, sx2, ox ) {
	let s0 = 0.0;
	let s1 = 0.0;
	let s2 = 0.0;
	let s3 = 0.0;
	let n0;
	let n1;
	let s;
	let t;
	let p;
	let i;
	let j;
	if ( Math.abs( sx1 ) <= Math.abs( sx2 ) ) {
		n0 = M;
		n1 = N;
		s = sx1;
		t = sx2;
	} else {
		n0 = N;
		n1 = M;
		s = sx2;
		t = sx1;
	}
	for ( j = 0; j < n1; j++ ) {
		p = ox + ( j * t );
		for ( i = 3; i < n0; i += 4 ) {
			s0 += 0.0 * X[ p ];
			s1 += 0.0 * X[ p + s ];
			s2 += 0.0 * X[ p + ( 2 * s ) ];
			s3 += 0.0 * X[ p + ( 3 * s ) ];
			p += 4 * s;
		}
		for ( i -= 3; i < n0; i++ ) {
			s0 += 0.0 * X[ p ];
			p += s;
		}
	}
	s0 += s1 + s2 + s3;
	return ( s0 - s0 !== 0.0 );
}

/**
* Computes B = α·op(A)·B or B = α·B·op(A) in the reference's order, with its zero skips (`IF (B(K,J).NE.ZERO)`,
* `IF (A(K,J).NE.ZERO)`).
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {PositiveInteger} M - number of rows of B
* @param {PositiveInteger} N - number of columns of B
* @param {number} alpha - nonzero scalar
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input/output matrix
* @param {integer} sb1 - stride of the first dimension of B
* @param {integer} sb2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @returns {Float64Array} `B`
*/
function referenceOrder( side, uplo, transa, diag, M, N, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB ) {
	const nounit = ( diag === 'non-unit' );
	const upper = ( uplo === 'upper' );
	let temp;
	let ia;
	let ib;
	let i;
	let j;
	let k;

	if ( side === 'left' ) {
		if ( transa === 'no-transpose' ) {
			// B := alpha*A*B
			if ( upper ) {
				for ( j = 0; j < N; j++ ) {
					for ( k = 0; k < M; k++ ) {
						ib = offsetB + (k * sb1) + (j * sb2);
						if ( B[ ib ] !== 0.0 ) {
							temp = alpha * B[ ib ];
							ia = offsetA + (k * sa2);
							for ( i = 0; i < k; i++ ) {
								B[ offsetB + (i * sb1) + (j * sb2) ] += temp * A[ ia ];
								ia += sa1;
							}
							if ( nounit ) {
								B[ ib ] = temp * A[ offsetA + (k * sa1) + (k * sa2) ];
							} else {
								B[ ib ] = temp;
							}
						}
					}
				}
			} else {
				// Lower
				for ( j = 0; j < N; j++ ) {
					for ( k = M - 1; k >= 0; k-- ) {
						ib = offsetB + (k * sb1) + (j * sb2);
						if ( B[ ib ] !== 0.0 ) {
							temp = alpha * B[ ib ];
							B[ ib ] = temp;
							if ( nounit ) {
								B[ ib ] = temp * A[ offsetA + (k * sa1) + (k * sa2) ];
							}
							ia = offsetA + (( k + 1 ) * sa1) + (k * sa2);
							for ( i = k + 1; i < M; i++ ) {
								B[ offsetB + (i * sb1) + (j * sb2) ] += temp * A[ ia ];
								ia += sa1;
							}
						}
					}
				}
			}
		} else if ( upper ) {
			// B := alpha*A**T*B, upper
			for ( j = 0; j < N; j++ ) {
				for ( i = M - 1; i >= 0; i-- ) {
					temp = B[ offsetB + (i * sb1) + (j * sb2) ];
					if ( nounit ) {
						temp *= A[ offsetA + (i * sa1) + (i * sa2) ];
					}
					ia = offsetA + (i * sa2);
					for ( k = 0; k < i; k++ ) {
						temp += A[ ia ] * B[ offsetB + (k * sb1) + (j * sb2) ];
						ia += sa1;
					}
					B[ offsetB + (i * sb1) + (j * sb2) ] = alpha * temp;
				}
			}
		} else {
			// B := alpha*A**T*B, lower
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					temp = B[ offsetB + (i * sb1) + (j * sb2) ];
					if ( nounit ) {
						temp *= A[ offsetA + (i * sa1) + (i * sa2) ];
					}
					for ( k = i + 1; k < M; k++ ) {
						temp += A[ offsetA + (k * sa1) + (i * sa2) ] * B[ offsetB + (k * sb1) + (j * sb2) ];
					}
					B[ offsetB + (i * sb1) + (j * sb2) ] = alpha * temp;
				}
			}
		}
	} else if ( transa === 'no-transpose' ) {
		// Right side: B := alpha*B*A
		if ( upper ) {
			for ( j = N - 1; j >= 0; j-- ) {
				temp = alpha;
				if ( nounit ) {
					temp *= A[ offsetA + (j * sa1) + (j * sa2) ];
				}
				ib = offsetB + (j * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
				for ( k = 0; k < j; k++ ) {
					if ( A[ offsetA + (k * sa1) + (j * sa2) ] !== 0.0 ) {
						temp = alpha * A[ offsetA + (k * sa1) + (j * sa2) ];
						for ( i = 0; i < M; i++ ) {
							B[ offsetB + (i * sb1) + (j * sb2) ] += temp * B[ offsetB + (i * sb1) + (k * sb2) ];
						}
					}
				}
			}
		} else {
			// Lower
			for ( j = 0; j < N; j++ ) {
				temp = alpha;
				if ( nounit ) {
					temp *= A[ offsetA + (j * sa1) + (j * sa2) ];
				}
				ib = offsetB + (j * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
				for ( k = j + 1; k < N; k++ ) {
					if ( A[ offsetA + (k * sa1) + (j * sa2) ] !== 0.0 ) {
						temp = alpha * A[ offsetA + (k * sa1) + (j * sa2) ];
						for ( i = 0; i < M; i++ ) {
							B[ offsetB + (i * sb1) + (j * sb2) ] += temp * B[ offsetB + (i * sb1) + (k * sb2) ];
						}
					}
				}
			}
		}
	} else if ( upper ) {
		// B := alpha*B*A**T, upper
		for ( k = 0; k < N; k++ ) {
			for ( j = 0; j < k; j++ ) {
				if ( A[ offsetA + (j * sa1) + (k * sa2) ] !== 0.0 ) {
					temp = alpha * A[ offsetA + (j * sa1) + (k * sa2) ];
					for ( i = 0; i < M; i++ ) {
						B[ offsetB + (i * sb1) + (j * sb2) ] += temp * B[ offsetB + (i * sb1) + (k * sb2) ];
					}
				}
			}
			temp = alpha;
			if ( nounit ) {
				temp *= A[ offsetA + (k * sa1) + (k * sa2) ];
			}
			if ( temp !== 1.0 ) {
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
			}
		}
	} else {
		// B := alpha*B*A**T, lower
		for ( k = N - 1; k >= 0; k-- ) {
			for ( j = k + 1; j < N; j++ ) {
				if ( A[ offsetA + (j * sa1) + (k * sa2) ] !== 0.0 ) {
					temp = alpha * A[ offsetA + (j * sa1) + (k * sa2) ];
					for ( i = 0; i < M; i++ ) {
						B[ offsetB + (i * sb1) + (j * sb2) ] += temp * B[ offsetB + (i * sb1) + (k * sb2) ];
					}
				}
			}
			temp = alpha;
			if ( nounit ) {
				temp *= A[ offsetA + (k * sa1) + (k * sa2) ];
			}
			if ( temp !== 1.0 ) {
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
			}
		}
	}
	return B;
}


// MAIN //

/**
* Performs one of the matrix-matrix operations.
* B := alpha_op(A)_B,  or  B := alpha_B_op(A)
*
* where alpha is a scalar, B is an M-by-N matrix, A is a unit or
* non-unit, upper or lower triangular matrix, and op(A) is A or A**T.
*
* ## Notes
*
* -   4×4 register-tiled kernel. Both `side` values and both `transa` values
*     fold into a single pair of directional kernels via effective strides:
*     `B := alpha*B*op(A)` is `B^T := alpha*op(A)^T*B^T`, i.e. a left-side
*     problem with B's strides swapped, A's strides swapped, and `uplo`
*     flipped; `transa` = 'transpose' swaps A's strides and flips `uplo`
*     again. The effective-upper kernel walks 4-row tiles top-down, the
*     effective-lower kernel bottom-up, so every row a tile reads is either
*     not yet overwritten or cached from the tile's own 4×4 diagonal corner
*     of B (held in registers before the tile is written).
* -   Each tile's K-loop splits into a uniform part (a standard 4×4 register
*     micro-kernel over strictly-off-corner rows) and the 4×4 triangular
*     corner (scalar, using the cached B values and honoring `diag`).
* -   The reference's `!== 0.0` skip-guards inside the loops are dropped
*     (dgemm precedent); the `alpha == 0` quick path is preserved.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} transa - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - triangular matrix
* @param {integer} strideA1 - stride of first dim of A
* @param {integer} strideA2 - stride of second dim of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - matrix, modified in-place
* @param {integer} strideB1 - stride of first dim of B
* @param {integer} strideB2 - stride of second dim of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @returns {Float64Array} B
*/
function dtrmm( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ) {
	// 16 register accumulators declared first — V8 register allocation is
	// sensitive to declaration order (see lib/blas/dgemm/lib/base.js).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33;

	// Cached 4x4 diagonal corner of B (read before the tile is overwritten):
	let b00, b01, b02, b03, b10, b11, b12, b13, b20, b21, b22, b23, b30, b31;
	let b32, b33;

	// Triangular 4x4 corner of A: t01 holds the (0,1) corner entry for the
	// upper kernel and the mirrored (1,0) entry for the lower kernel, etc.
	let t01, t02, t03, t12, t13, t23, d0, d1, d2, d3, a0, a1, a2, a3, e0, e1;
	let e2, e3, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, temp, eup, ea1, ea2;
	let eb1, eb2, tmp, pd, pb, pw, pa, nr, nc, i0, i, j, l;

	if ( M === 0 || N === 0 ) {
		return B;
	}
	// When alpha is zero, set B to zero:
	if ( alpha === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			pb = offsetB + ( j * strideB2 );
			for ( i = 0; i < M; i++ ) {
				B[ pb ] = 0.0;
				pb += strideB1;
			}
		}
		return B;
	}

	const nounit = ( diag === 'non-unit' );
	eup = ( uplo === 'upper' );

	// Fold `side` and `transa` into effective strides so a single pair of
	// directional kernels covers all eight (side, uplo, transa) cases.
	// Right side: B := alpha*B*op(A) is B^T := alpha*op(A)^T*B^T — a
	// left-side problem on the transposed (stride-swapped) operands with
	// `uplo` flipped.
	if ( side === 'left' ) {
		nr = M;
		nc = N;
		ea1 = strideA1;
		ea2 = strideA2;
		eb1 = strideB1;
		eb2 = strideB2;
	} else {
		nr = N;
		nc = M;
		ea1 = strideA2;
		ea2 = strideA1;
		eb1 = strideB2;
		eb2 = strideB1;
		eup = !eup;
	}
	// Transposing A swaps its strides and flips the stored triangle. Conjugation
	// is a no-op for a real routine, so every transpose form is handled the same
	// way; branch on "not no-transpose" (matching the reference's
	// LSAME(TRANSA,'N')):
	if ( transa !== 'no-transpose' ) {
		tmp = ea1;
		ea1 = ea2;
		ea2 = tmp;
		eup = !eup;
	}

	// Effective problem: X := alpha*T*X, where X is `nr`-by-`nc` with strides
	// (eb1, eb2) and T is `nr`-by-`nr` triangular with strides (ea1, ea2) and
	// stored triangle `eup`. X_new[i][j] depends on X_old[l][j] with l >= i
	// (upper) or l <= i (lower), so 4-row tiles are processed top-down
	// (upper) or bottom-up (lower) and only the tile's own corner needs
	// caching.
	// Zero skips (ticket 0156): the reference skips an update whose multiplier
	// is zero (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the
	// product by the diagonal inside the skip; `IF (A(K,J).NE.ZERO)` on the
	// right). The tiled path below multiplies anyway, which changes the result
	// only when the other factor is an Inf or NaN (0*Inf = NaN). Such calls
	// run the reference order instead: a non-finite alpha, an Inf or NaN in
	// the part of A that is read, or on the right a zero in A's strict
	// triangle next to an Inf or NaN in B.
	if ( eup ) {
		l = scanTriangle( nr, nounit, side !== 'left', A, ea1, ea2, offsetA );
	} else {
		l = scanTriangle( nr, nounit, side !== 'left', A, ea2, ea1, offsetA );
	}
	if ( alpha - alpha !== 0.0 || l === 2 || ( l === 1 && hasNonFinite( M, N, B, strideB1, strideB2, offsetB ) ) ) { // eslint-disable-line max-len
		return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
	}

	const mb = nr - ( nr % 4 );
	const nb4 = nc - ( nc % 4 );
	if ( eup ) {
		// Upper: top-down.
		for ( i0 = 0; i0 < mb; i0 += 4 ) {
			// Load the 4x4 triangular corner of A at (i0, i0):
			pd = offsetA + ( i0 * ea1 ) + ( i0 * ea2 );
			t01 = A[ pd + ea2 ];
			t02 = A[ pd + ( 2 * ea2 ) ];
			t03 = A[ pd + ( 3 * ea2 ) ];
			t12 = A[ pd + ea1 + ( 2 * ea2 ) ];
			t13 = A[ pd + ea1 + ( 3 * ea2 ) ];
			t23 = A[ pd + ( 2 * ea1 ) + ( 3 * ea2 ) ];
			if ( nounit ) {
				d0 = A[ pd ];
				d1 = A[ pd + ea1 + ea2 ];
				d2 = A[ pd + ( 2 * ( ea1 + ea2 ) ) ];
				d3 = A[ pd + ( 3 * ( ea1 + ea2 ) ) ];
			} else {
				d0 = 1.0;
				d1 = 1.0;
				d2 = 1.0;
				d3 = 1.0;
			}
			for ( j = 0; j < nb4; j += 4 ) {
				// Cache the 4x4 diagonal corner of B before overwriting:
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				pw = pb;
				b00 = B[ pw ]; b10 = B[ pw + eb1 ]; b20 = B[ pw + ( 2 * eb1 ) ]; b30 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b01 = B[ pw ]; b11 = B[ pw + eb1 ]; b21 = B[ pw + ( 2 * eb1 ) ]; b31 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b02 = B[ pw ]; b12 = B[ pw + eb1 ]; b22 = B[ pw + ( 2 * eb1 ) ]; b32 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b03 = B[ pw ]; b13 = B[ pw + eb1 ]; b23 = B[ pw + ( 2 * eb1 ) ]; b33 = B[ pw + ( 3 * eb1 ) ];

				c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
				c01 = 0.0; c11 = 0.0; c21 = 0.0; c31 = 0.0;
				c02 = 0.0; c12 = 0.0; c22 = 0.0; c32 = 0.0;
				c03 = 0.0; c13 = 0.0; c23 = 0.0; c33 = 0.0;

				// Uniform part: rows l >= i0+4 of X are not yet overwritten.
				pa0 = pd + ( 4 * ea2 );
				pa1 = pa0 + ea1;
				pa2 = pa1 + ea1;
				pa3 = pa2 + ea1;
				pb0 = offsetB + ( ( i0 + 4 ) * eb1 ) + ( j * eb2 );
				pb1 = pb0 + eb2;
				pb2 = pb1 + eb2;
				pb3 = pb2 + eb2;
				for ( l = i0 + 4; l < nr; l++ ) {
					a0 = A[ pa0 ]; a1 = A[ pa1 ]; a2 = A[ pa2 ]; a3 = A[ pa3 ];
					e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
					c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
					c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
					c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
					c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
					pa0 += ea2; pa1 += ea2; pa2 += ea2; pa3 += ea2;
					pb0 += eb1; pb1 += eb1; pb2 += eb1; pb3 += eb1;
				}

				// Triangular corner (cached B values; `diag` honored via d*):
				c00 += ( d0 * b00 ) + ( t01 * b10 ) + ( t02 * b20 ) + ( t03 * b30 );
				c01 += ( d0 * b01 ) + ( t01 * b11 ) + ( t02 * b21 ) + ( t03 * b31 );
				c02 += ( d0 * b02 ) + ( t01 * b12 ) + ( t02 * b22 ) + ( t03 * b32 );
				c03 += ( d0 * b03 ) + ( t01 * b13 ) + ( t02 * b23 ) + ( t03 * b33 );
				c10 += ( d1 * b10 ) + ( t12 * b20 ) + ( t13 * b30 );
				c11 += ( d1 * b11 ) + ( t12 * b21 ) + ( t13 * b31 );
				c12 += ( d1 * b12 ) + ( t12 * b22 ) + ( t13 * b32 );
				c13 += ( d1 * b13 ) + ( t12 * b23 ) + ( t13 * b33 );
				c20 += ( d2 * b20 ) + ( t23 * b30 );
				c21 += ( d2 * b21 ) + ( t23 * b31 );
				c22 += ( d2 * b22 ) + ( t23 * b32 );
				c23 += ( d2 * b23 ) + ( t23 * b33 );
				c30 += d3 * b30;
				c31 += d3 * b31;
				c32 += d3 * b32;
				c33 += d3 * b33;

				pw = pb;
				B[ pw ] = alpha * c00; B[ pw + eb1 ] = alpha * c10; B[ pw + ( 2 * eb1 ) ] = alpha * c20; B[ pw + ( 3 * eb1 ) ] = alpha * c30;
				pw += eb2;
				B[ pw ] = alpha * c01; B[ pw + eb1 ] = alpha * c11; B[ pw + ( 2 * eb1 ) ] = alpha * c21; B[ pw + ( 3 * eb1 ) ] = alpha * c31;
				pw += eb2;
				B[ pw ] = alpha * c02; B[ pw + eb1 ] = alpha * c12; B[ pw + ( 2 * eb1 ) ] = alpha * c22; B[ pw + ( 3 * eb1 ) ] = alpha * c32;
				pw += eb2;
				B[ pw ] = alpha * c03; B[ pw + eb1 ] = alpha * c13; B[ pw + ( 2 * eb1 ) ] = alpha * c23; B[ pw + ( 3 * eb1 ) ] = alpha * c33;
			}
			// Edge columns [nb4, nc): 4x1 kernel.
			for ( j = nb4; j < nc; j++ ) {
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				b00 = B[ pb ]; b10 = B[ pb + eb1 ]; b20 = B[ pb + ( 2 * eb1 ) ]; b30 = B[ pb + ( 3 * eb1 ) ];
				c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
				pa0 = pd + ( 4 * ea2 );
				pa1 = pa0 + ea1;
				pa2 = pa1 + ea1;
				pa3 = pa2 + ea1;
				pb0 = offsetB + ( ( i0 + 4 ) * eb1 ) + ( j * eb2 );
				for ( l = i0 + 4; l < nr; l++ ) {
					e0 = B[ pb0 ];
					c00 += A[ pa0 ] * e0; c10 += A[ pa1 ] * e0; c20 += A[ pa2 ] * e0; c30 += A[ pa3 ] * e0;
					pa0 += ea2; pa1 += ea2; pa2 += ea2; pa3 += ea2;
					pb0 += eb1;
				}
				c00 += ( d0 * b00 ) + ( t01 * b10 ) + ( t02 * b20 ) + ( t03 * b30 );
				c10 += ( d1 * b10 ) + ( t12 * b20 ) + ( t13 * b30 );
				c20 += ( d2 * b20 ) + ( t23 * b30 );
				c30 += d3 * b30;
				B[ pb ] = alpha * c00; B[ pb + eb1 ] = alpha * c10; B[ pb + ( 2 * eb1 ) ] = alpha * c20; B[ pb + ( 3 * eb1 ) ] = alpha * c30;
			}
		}
		// Remainder rows [mb, nr), processed last (tiles above already
		// consumed their old values); each row only reads rows below itself.
		for ( i = mb; i < nr; i++ ) {
			for ( j = 0; j < nc; j++ ) {
				pb = offsetB + ( i * eb1 ) + ( j * eb2 );
				temp = ( nounit ) ? A[ offsetA + ( i * ( ea1 + ea2 ) ) ] * B[ pb ] : B[ pb ];
				pa = offsetA + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb0 = pb + eb1;
				for ( l = i + 1; l < nr; l++ ) {
					temp += A[ pa ] * B[ pb0 ];
					pa += ea2;
					pb0 += eb1;
				}
				B[ pb ] = alpha * temp;
			}
		}
	} else {
		// Lower: bottom-up. Remainder rows [mb, nr) go first (descending);
		// each reads only rows above itself, which are still old.
		for ( i = nr - 1; i >= mb; i-- ) {
			for ( j = 0; j < nc; j++ ) {
				pb = offsetB + ( i * eb1 ) + ( j * eb2 );
				temp = ( nounit ) ? A[ offsetA + ( i * ( ea1 + ea2 ) ) ] * B[ pb ] : B[ pb ];
				pa = offsetA + ( i * ea1 );
				pb0 = offsetB + ( j * eb2 );
				for ( l = 0; l < i; l++ ) {
					temp += A[ pa ] * B[ pb0 ];
					pa += ea2;
					pb0 += eb1;
				}
				B[ pb ] = alpha * temp;
			}
		}
		for ( i0 = mb - 4; i0 >= 0; i0 -= 4 ) {
			// Load the mirrored 4x4 triangular corner of A at (i0, i0):
			// here t01 = A(i0+1, i0), t02 = A(i0+2, i0), t12 = A(i0+2, i0+1), ...
			pd = offsetA + ( i0 * ea1 ) + ( i0 * ea2 );
			t01 = A[ pd + ea1 ];
			t02 = A[ pd + ( 2 * ea1 ) ];
			t03 = A[ pd + ( 3 * ea1 ) ];
			t12 = A[ pd + ( 2 * ea1 ) + ea2 ];
			t13 = A[ pd + ( 3 * ea1 ) + ea2 ];
			t23 = A[ pd + ( 3 * ea1 ) + ( 2 * ea2 ) ];
			if ( nounit ) {
				d0 = A[ pd ];
				d1 = A[ pd + ea1 + ea2 ];
				d2 = A[ pd + ( 2 * ( ea1 + ea2 ) ) ];
				d3 = A[ pd + ( 3 * ( ea1 + ea2 ) ) ];
			} else {
				d0 = 1.0;
				d1 = 1.0;
				d2 = 1.0;
				d3 = 1.0;
			}
			for ( j = 0; j < nb4; j += 4 ) {
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				pw = pb;
				b00 = B[ pw ]; b10 = B[ pw + eb1 ]; b20 = B[ pw + ( 2 * eb1 ) ]; b30 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b01 = B[ pw ]; b11 = B[ pw + eb1 ]; b21 = B[ pw + ( 2 * eb1 ) ]; b31 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b02 = B[ pw ]; b12 = B[ pw + eb1 ]; b22 = B[ pw + ( 2 * eb1 ) ]; b32 = B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b03 = B[ pw ]; b13 = B[ pw + eb1 ]; b23 = B[ pw + ( 2 * eb1 ) ]; b33 = B[ pw + ( 3 * eb1 ) ];

				c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
				c01 = 0.0; c11 = 0.0; c21 = 0.0; c31 = 0.0;
				c02 = 0.0; c12 = 0.0; c22 = 0.0; c32 = 0.0;
				c03 = 0.0; c13 = 0.0; c23 = 0.0; c33 = 0.0;

				// Uniform part: rows l < i0 of X are not yet overwritten.
				pa0 = offsetA + ( i0 * ea1 );
				pa1 = pa0 + ea1;
				pa2 = pa1 + ea1;
				pa3 = pa2 + ea1;
				pb0 = offsetB + ( j * eb2 );
				pb1 = pb0 + eb2;
				pb2 = pb1 + eb2;
				pb3 = pb2 + eb2;
				for ( l = 0; l < i0; l++ ) {
					a0 = A[ pa0 ]; a1 = A[ pa1 ]; a2 = A[ pa2 ]; a3 = A[ pa3 ];
					e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
					c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
					c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
					c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
					c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
					pa0 += ea2; pa1 += ea2; pa2 += ea2; pa3 += ea2;
					pb0 += eb1; pb1 += eb1; pb2 += eb1; pb3 += eb1;
				}

				// Triangular corner (mirrored):
				c00 += d0 * b00;
				c01 += d0 * b01;
				c02 += d0 * b02;
				c03 += d0 * b03;
				c10 += ( t01 * b00 ) + ( d1 * b10 );
				c11 += ( t01 * b01 ) + ( d1 * b11 );
				c12 += ( t01 * b02 ) + ( d1 * b12 );
				c13 += ( t01 * b03 ) + ( d1 * b13 );
				c20 += ( t02 * b00 ) + ( t12 * b10 ) + ( d2 * b20 );
				c21 += ( t02 * b01 ) + ( t12 * b11 ) + ( d2 * b21 );
				c22 += ( t02 * b02 ) + ( t12 * b12 ) + ( d2 * b22 );
				c23 += ( t02 * b03 ) + ( t12 * b13 ) + ( d2 * b23 );
				c30 += ( t03 * b00 ) + ( t13 * b10 ) + ( t23 * b20 ) + ( d3 * b30 );
				c31 += ( t03 * b01 ) + ( t13 * b11 ) + ( t23 * b21 ) + ( d3 * b31 );
				c32 += ( t03 * b02 ) + ( t13 * b12 ) + ( t23 * b22 ) + ( d3 * b32 );
				c33 += ( t03 * b03 ) + ( t13 * b13 ) + ( t23 * b23 ) + ( d3 * b33 );

				pw = pb;
				B[ pw ] = alpha * c00; B[ pw + eb1 ] = alpha * c10; B[ pw + ( 2 * eb1 ) ] = alpha * c20; B[ pw + ( 3 * eb1 ) ] = alpha * c30;
				pw += eb2;
				B[ pw ] = alpha * c01; B[ pw + eb1 ] = alpha * c11; B[ pw + ( 2 * eb1 ) ] = alpha * c21; B[ pw + ( 3 * eb1 ) ] = alpha * c31;
				pw += eb2;
				B[ pw ] = alpha * c02; B[ pw + eb1 ] = alpha * c12; B[ pw + ( 2 * eb1 ) ] = alpha * c22; B[ pw + ( 3 * eb1 ) ] = alpha * c32;
				pw += eb2;
				B[ pw ] = alpha * c03; B[ pw + eb1 ] = alpha * c13; B[ pw + ( 2 * eb1 ) ] = alpha * c23; B[ pw + ( 3 * eb1 ) ] = alpha * c33;
			}
			// Edge columns [nb4, nc): 4x1 kernel.
			for ( j = nb4; j < nc; j++ ) {
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				b00 = B[ pb ]; b10 = B[ pb + eb1 ]; b20 = B[ pb + ( 2 * eb1 ) ]; b30 = B[ pb + ( 3 * eb1 ) ];
				c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
				pa0 = offsetA + ( i0 * ea1 );
				pa1 = pa0 + ea1;
				pa2 = pa1 + ea1;
				pa3 = pa2 + ea1;
				pb0 = offsetB + ( j * eb2 );
				for ( l = 0; l < i0; l++ ) {
					e0 = B[ pb0 ];
					c00 += A[ pa0 ] * e0; c10 += A[ pa1 ] * e0; c20 += A[ pa2 ] * e0; c30 += A[ pa3 ] * e0;
					pa0 += ea2; pa1 += ea2; pa2 += ea2; pa3 += ea2;
					pb0 += eb1;
				}
				c00 += d0 * b00;
				c10 += ( t01 * b00 ) + ( d1 * b10 );
				c20 += ( t02 * b00 ) + ( t12 * b10 ) + ( d2 * b20 );
				c30 += ( t03 * b00 ) + ( t13 * b10 ) + ( t23 * b20 ) + ( d3 * b30 );
				B[ pb ] = alpha * c00; B[ pb + eb1 ] = alpha * c10; B[ pb + ( 2 * eb1 ) ] = alpha * c20; B[ pb + ( 3 * eb1 ) ] = alpha * c30;
			}
		}
	}
	return B;
}


// EXPORTS //

export default dtrmm;
