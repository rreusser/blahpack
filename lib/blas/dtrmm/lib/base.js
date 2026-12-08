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

// VARIABLES //

// Strip length; PS holds alpha*T(i0+r,l) for one 4-row tile of the triangle, interleaved by l (fixed size, not workspace):
const KS = 4096;
const PS = new Float64Array( 4 * KS );

// Order of the triangle from which B is prescaled in place by alpha on the left without a transpose (below it, alpha multiplies each entry of B where it is read):
const PRE = 128;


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
* Forms `alpha` times four rows of a triangle's uniform part in the strip `PS`, interleaved by `l`.
*
* ## Notes
*
* -   `PS[ (4*m) + r ] = alpha * A[ oa + (r*s1) + (m*s2) ]` for `r = 0, ..., 3` and `m = 0, ..., len-1`: the
*     products `TEMP = ALPHA*A(K,J)` the reference multiplies by on the right side, formed once per tile row.
*
* @private
* @param {NonNegativeInteger} len - number of entries per row (at most `KS`)
* @param {number} alpha - scalar
* @param {Float64Array} A - matrix
* @param {integer} s1 - stride between the four rows
* @param {integer} s2 - stride along a row, in the order of the sum
* @param {NonNegativeInteger} oa - index of the first entry of the first row
* @returns {void}
*/
function stripScale( len, alpha, A, s1, s2, oa ) {
	let pa;
	let q;
	let m;
	pa = oa;
	q = 0;
	for ( m = 0; m < len; m++ ) {
		PS[ q ] = alpha * A[ pa ];
		PS[ q + 1 ] = alpha * A[ pa + s1 ];
		PS[ q + 2 ] = alpha * A[ pa + ( 2 * s1 ) ];
		PS[ q + 3 ] = alpha * A[ pa + ( 3 * s1 ) ];
		pa += s2;
		q += 4;
	}
}

/**
* Returns one entry of the effective product `X := T*X` with the reference's zero skips, for an entry whose tiled sum is zero.
*
* ## Notes
*
* -   The tiled kernel adds every term; the reference skips a term whose multiplier is zero (`IF (B(K,J).NE.ZERO)` on
*     the left without a transpose, `IF (A(K,J).NE.ZERO)` on the right).
*     A skipped term is a signed zero, so the two sums differ only when the result is zero, and then only in its sign.
*     This sums again in the same order (diagonal term first, then away from the diagonal) with the skips. X is
*     still unchanged in every row it reads.
* -   On the left the start for a zero `B(K,J)` is that zero as given (the reference leaves it); when B was
*     prescaled in place, that is the prescaled zero `alpha*B(K,J)`, negated back when `alpha < 0`.
*
* @private
* @param {integer} zmode - `1`: left, no transpose (skip zero entries of X); `2`: right (skip zero entries of T)
* @param {number} sb - factor on X's entries (`alpha` on the left without a transpose when X is not prescaled, else `1`)
* @param {boolean} flip - whether X was prescaled in place by a negative alpha (a zero entry's sign is flipped back)
* @param {number} sa - factor on T's entries (`alpha` on the right, else `1`)
* @param {number} su - unit diagonal coefficient
* @param {boolean} nounit - whether the diagonal is read
* @param {boolean} eup - whether T is upper triangular
* @param {boolean} desc - whether a lower T's sum runs from the diagonal down to row 0
* @param {NonNegativeInteger} nr - order of T
* @param {Float64Array} A - triangular matrix
* @param {integer} ea1 - row stride of T
* @param {integer} ea2 - column stride of T
* @param {NonNegativeInteger} oa - index of T(0,0)
* @param {Float64Array} B - matrix X
* @param {integer} eb1 - row stride of X
* @param {integer} eb2 - column stride of X
* @param {NonNegativeInteger} ob - index of X(0,0)
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
* @returns {number} the entry
*/
function refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, oa, B, eb1, eb2, ob, i, j ) {
	let temp;
	let sta;
	let stb;
	let pa;
	let pb;
	let a;
	let b;
	let l;
	let n;
	b = B[ ob + ( i * eb1 ) + ( j * eb2 ) ];
	if ( zmode === 1 ) {
		if ( b === 0.0 ) {
			temp = ( flip ) ? -b : b;
		} else {
			temp = ( nounit ) ? A[ oa + ( i * ( ea1 + ea2 ) ) ] * ( sb * b ) : sb * b;
		}
	} else {
		temp = ( ( nounit ) ? sa * A[ oa + ( i * ( ea1 + ea2 ) ) ] : su ) * b;
	}
	if ( eup ) {
		l = i + 1;
		n = nr - i - 1;
		sta = ea2;
		stb = eb1;
	} else if ( desc ) {
		l = i - 1;
		n = i;
		sta = -ea2;
		stb = -eb1;
	} else {
		l = 0;
		n = i;
		sta = ea2;
		stb = eb1;
	}
	pa = oa + ( i * ea1 ) + ( l * ea2 );
	pb = ob + ( l * eb1 ) + ( j * eb2 );
	for ( l = 0; l < n; l++ ) {
		if ( zmode === 1 ) {
			b = B[ pb ];
			if ( b !== 0.0 ) {
				temp += A[ pa ] * ( sb * b );
			}
		} else {
			a = A[ pa ];
			if ( a !== 0.0 ) {
				temp += ( sa * a ) * B[ pb ];
			}
		}
		pa += sta;
		pb += stb;
	}
	return temp;
}

/**
* Computes one column of `B := alpha*A*B` (left side, no transpose) with the reference's loops, when its first `r0` entries are already scaled by alpha.
*
* ## Notes
*
* -   The reference forms `TEMP = ALPHA*B(K,J)` for each nonzero `B(K,J)` (`IF (B(K,J).NE.ZERO)`) and leaves a zero
*     `B(K,J)` as it is. Entries before `r0` hold `TEMP` (zero only where `B(K,J)` was, since none underflowed; a zero
*     is flipped back when `alpha < 0`); entries from `r0` on hold `B(K,J)`. Every entry of the column is read
*     before the reference's loops change it, as in the reference.
*
* @private
* @param {boolean} nounit - whether the diagonal is read
* @param {boolean} upper - whether A is upper triangular
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar
* @param {boolean} flip - whether `alpha < 0`
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @param {NonNegativeInteger} oa - index of A(0,0)
* @param {Float64Array} B - matrix
* @param {integer} sb1 - stride of the first dimension of B
* @param {NonNegativeInteger} ob - index of the column's first entry
* @param {NonNegativeInteger} r0 - number of entries already scaled
* @returns {void}
*/
function mixedColumn( nounit, upper, M, alpha, flip, A, sa1, sa2, oa, B, sb1, ob, r0 ) {
	let temp;
	let pk;
	let x;
	let i;
	let k;
	for ( k = ( upper ) ? 0 : M - 1; k >= 0 && k < M; k += ( upper ) ? 1 : -1 ) {
		pk = ob + ( k * sb1 );
		x = B[ pk ];
		if ( x === 0.0 ) {
			if ( k < r0 && flip ) {
				B[ pk ] = -x;
			}
		} else {
			temp = ( k < r0 ) ? x : alpha * x;
			if ( upper ) {
				for ( i = 0; i < k; i++ ) {
					B[ ob + ( i * sb1 ) ] += temp * A[ oa + ( i * sa1 ) + ( k * sa2 ) ];
				}
				B[ pk ] = ( nounit ) ? temp * A[ oa + ( k * ( sa1 + sa2 ) ) ] : temp;
			} else {
				B[ pk ] = ( nounit ) ? temp * A[ oa + ( k * ( sa1 + sa2 ) ) ] : temp;
				for ( i = k + 1; i < M; i++ ) {
					B[ ob + ( i * sb1 ) ] += temp * A[ oa + ( i * sa1 ) + ( k * sa2 ) ];
				}
			}
		}
	}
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
*     corner (scalar, using the cached B values and honoring `diag`). Each
*     entry is summed in the reference's order: the diagonal term first, then
*     one term at a time away from the diagonal, with `alpha` where the
*     reference applies it (on B, on the sum, or on A; see below).
* -   The reference's `!== 0.0` skip-guards change a finite result only in the
*     sign of a zero: a result computed as zero is recomputed with the skips
*     (`refEntry`). A call where an Inf or NaN could meet a skipped zero runs
*     the reference's loops instead. The `alpha == 0` quick path is preserved.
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
	let eb1, eb2, tmp, pd, pb, pw, pa, nr, nc, i0, i, j, l, sa, sc, sx, sta, stb, n4, len, X, px, xs1;
	let xs2, zmode, flip, zs, sb;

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
	zs = l;
	if ( alpha - alpha !== 0.0 || l === 2 || ( l === 1 && hasNonFinite( M, N, B, strideB1, strideB2, offsetB ) ) ) { // eslint-disable-line max-len
		return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
	}


	// Reference order on finite data. Where alpha goes (the reference's
	// association):
	//   left, no-transpose: TEMP = ALPHA*B(K,J), term TEMP*A(I,K): B is
	//   prescaled by alpha in place (the products have the bits of TEMP);
	//   left, transpose: the sum is formed, then B = ALPHA*TEMP: sc = alpha;
	//   right: TEMP = ALPHA*A(K,J), term TEMP*B(I,K): sa = alpha, applied to
	//   each entry of A (through the strip PS in the 4x4 kernel).
	// Order of each sum (effective problem, diagonal term first):
	//   effective upper: l = i+1, i+2, ... (corner, then uniform ascending);
	//   effective lower: ascending l = 0, ..., i-1 (uniform, then corner)
	//   for (left, transpose) and (right, no-transpose); descending
	//   l = i-1, ..., 0 (corner, then uniform descending) for
	//   (left, no-transpose) and (right, transpose).
	const left = ( side === 'left' );
	const notrans = ( transa === 'no-transpose' );
	sa = 1.0;
	sc = 1.0;
	zmode = 0;
	sb = 1.0;
	flip = false;
	if ( left && notrans ) {
		zmode = 1;
		if ( alpha !== 1.0 && nr < PRE ) {
			// Small triangle: multiply each entry of B by alpha where it is read (an O(M*N) pass would cost more).
			sb = alpha;
		} else if ( alpha !== 1.0 ) {
			flip = ( alpha < 0.0 );
			for ( j = 0; j < N; j++ ) {
				pb = offsetB + ( j * strideB2 );
				for ( i = 0; i < M; i++ ) {
					temp = alpha * B[ pb ];
					// alpha*B(K,J) can underflow to a zero where B(K,J) is not; the reference does not skip that term, but a prescaled zero would read as a skip:
					if ( temp === 0.0 && B[ pb ] !== 0.0 ) {
						break;
					}
					B[ pb ] = temp;
					pb += strideB1;
				}
				if ( i < M ) {
					// Finish this column with the reference's loops (its first i entries are already scaled), and leave every later column to them (each column of B is independent):
					mixedColumn( nounit, eup, M, alpha, flip, A, strideA1, strideA2, offsetA, B, strideB1, offsetB + ( j * strideB2 ), i ); // eslint-disable-line max-len
					if ( j + 1 < N ) {
						referenceOrder( side, uplo, transa, diag, M, N - j - 1, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + ( ( j + 1 ) * strideB2 ) ); // eslint-disable-line max-len
					}
					nc = j;
					break;
				}
			}
		}
	} else if ( left ) {
		sc = alpha;
	} else {
		sa = alpha;
		zmode = ( zs === 1 ) ? 2 : 0;
	}
	const desc = ( left === notrans );

	// Unit diagonal coefficient: ALPHA on the right (TEMP = ALPHA), else 1.
	const su = sa;

	const mb = nr - ( nr % 4 );
	const nb4 = nc - ( nc % 4 );
	if ( eup ) {
		// Upper: top-down.
		for ( i0 = 0; i0 < mb; i0 += 4 ) {
			// Load the 4x4 triangular corner of A at (i0, i0):
			pd = offsetA + ( i0 * ea1 ) + ( i0 * ea2 );
			t01 = sa * A[ pd + ea2 ];
			t02 = sa * A[ pd + ( 2 * ea2 ) ];
			t03 = sa * A[ pd + ( 3 * ea2 ) ];
			t12 = sa * A[ pd + ea1 + ( 2 * ea2 ) ];
			t13 = sa * A[ pd + ea1 + ( 3 * ea2 ) ];
			t23 = sa * A[ pd + ( 2 * ea1 ) + ( 3 * ea2 ) ];
			if ( nounit ) {
				d0 = sa * A[ pd ];
				d1 = sa * A[ pd + ea1 + ea2 ];
				d2 = sa * A[ pd + ( 2 * ( ea1 + ea2 ) ) ];
				d3 = sa * A[ pd + ( 3 * ( ea1 + ea2 ) ) ];
			} else {
				d0 = su;
				d1 = su;
				d2 = su;
				d3 = su;
			}
			// Operand of the uniform part (rows l >= i0+4): A itself, or alpha*A formed once in the strip, or (longer than the strip) alpha*A in the loop.
			len = nr - i0 - 4;
			X = A;
			px = pd + ( 4 * ea2 );
			xs1 = ea1;
			xs2 = ea2;
			sx = 1.0;
			if ( sa !== 1.0 ) {
				if ( len <= KS ) {
					stripScale( len, sa, A, ea1, ea2, px );
					X = PS;
					px = 0;
					xs1 = 1;
					xs2 = 4;
				} else {
					sx = sa;
				}
			}
			for ( j = 0; j < nb4; j += 4 ) {
				// Cache the 4x4 diagonal corner of B before overwriting:
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				pw = pb;
				b00 = sb * B[ pw ]; b10 = sb * B[ pw + eb1 ]; b20 = sb * B[ pw + ( 2 * eb1 ) ]; b30 = sb * B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b01 = sb * B[ pw ]; b11 = sb * B[ pw + eb1 ]; b21 = sb * B[ pw + ( 2 * eb1 ) ]; b31 = sb * B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b02 = sb * B[ pw ]; b12 = sb * B[ pw + eb1 ]; b22 = sb * B[ pw + ( 2 * eb1 ) ]; b32 = sb * B[ pw + ( 3 * eb1 ) ];
				pw += eb2;
				b03 = sb * B[ pw ]; b13 = sb * B[ pw + eb1 ]; b23 = sb * B[ pw + ( 2 * eb1 ) ]; b33 = sb * B[ pw + ( 3 * eb1 ) ];

				// Diagonal term first, then the corner in ascending l:
				c00 = d0 * b00; c00 += t01 * b10; c00 += t02 * b20; c00 += t03 * b30;
				c01 = d0 * b01; c01 += t01 * b11; c01 += t02 * b21; c01 += t03 * b31;
				c02 = d0 * b02; c02 += t01 * b12; c02 += t02 * b22; c02 += t03 * b32;
				c03 = d0 * b03; c03 += t01 * b13; c03 += t02 * b23; c03 += t03 * b33;
				c10 = d1 * b10; c10 += t12 * b20; c10 += t13 * b30;
				c11 = d1 * b11; c11 += t12 * b21; c11 += t13 * b31;
				c12 = d1 * b12; c12 += t12 * b22; c12 += t13 * b32;
				c13 = d1 * b13; c13 += t12 * b23; c13 += t13 * b33;
				c20 = d2 * b20; c20 += t23 * b30;
				c21 = d2 * b21; c21 += t23 * b31;
				c22 = d2 * b22; c22 += t23 * b32;
				c23 = d2 * b23; c23 += t23 * b33;
				c30 = d3 * b30;
				c31 = d3 * b31;
				c32 = d3 * b32;
				c33 = d3 * b33;

				// Uniform part, ascending: rows l >= i0+4 of X are not yet overwritten.
				pa0 = px;
				pa1 = pa0 + xs1;
				pa2 = pa1 + xs1;
				pa3 = pa2 + xs1;
				pb0 = offsetB + ( ( i0 + 4 ) * eb1 ) + ( j * eb2 );
				pb1 = pb0 + eb2;
				pb2 = pb1 + eb2;
				pb3 = pb2 + eb2;
				if ( sx === 1.0 && sb === 1.0 ) {
					for ( l = 0; l < len; l++ ) {
						a0 = X[ pa0 ]; a1 = X[ pa1 ]; a2 = X[ pa2 ]; a3 = X[ pa3 ];
						e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
						c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
						c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
						c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
						c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
						pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
						pb0 += eb1; pb1 += eb1; pb2 += eb1; pb3 += eb1;
					}
				} else if ( sx === 1.0 ) {
					for ( l = 0; l < len; l++ ) {
						a0 = X[ pa0 ]; a1 = X[ pa1 ]; a2 = X[ pa2 ]; a3 = X[ pa3 ];
						e0 = sb * B[ pb0 ]; e1 = sb * B[ pb1 ]; e2 = sb * B[ pb2 ]; e3 = sb * B[ pb3 ];
						c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
						c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
						c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
						c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
						pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
						pb0 += eb1; pb1 += eb1; pb2 += eb1; pb3 += eb1;
					}
				} else {
					for ( l = 0; l < len; l++ ) {
						a0 = sx * X[ pa0 ]; a1 = sx * X[ pa1 ]; a2 = sx * X[ pa2 ]; a3 = sx * X[ pa3 ];
						e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
						c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
						c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
						c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
						c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
						pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
						pb0 += eb1; pb1 += eb1; pb2 += eb1; pb3 += eb1;
					}
				}

				if ( zmode !== 0 ) {
					// A zero result may carry a sign that the reference's zero skips decide: recompute it with the skips.
					if ( c00 === 0.0 ) {
						c00 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j );
					}
					if ( c10 === 0.0 ) {
						c10 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j );
					}
					if ( c20 === 0.0 ) {
						c20 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j );
					}
					if ( c30 === 0.0 ) {
						c30 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j );
					}
					if ( c01 === 0.0 ) {
						c01 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 1 );
					}
					if ( c11 === 0.0 ) {
						c11 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 1 );
					}
					if ( c21 === 0.0 ) {
						c21 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 1 );
					}
					if ( c31 === 0.0 ) {
						c31 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 1 );
					}
					if ( c02 === 0.0 ) {
						c02 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 2 );
					}
					if ( c12 === 0.0 ) {
						c12 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 2 );
					}
					if ( c22 === 0.0 ) {
						c22 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 2 );
					}
					if ( c32 === 0.0 ) {
						c32 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 2 );
					}
					if ( c03 === 0.0 ) {
						c03 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 3 );
					}
					if ( c13 === 0.0 ) {
						c13 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 3 );
					}
					if ( c23 === 0.0 ) {
						c23 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 3 );
					}
					if ( c33 === 0.0 ) {
						c33 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 3 );
					}
				}
				pw = pb;
				B[ pw ] = sc * c00; B[ pw + eb1 ] = sc * c10; B[ pw + ( 2 * eb1 ) ] = sc * c20; B[ pw + ( 3 * eb1 ) ] = sc * c30;
				pw += eb2;
				B[ pw ] = sc * c01; B[ pw + eb1 ] = sc * c11; B[ pw + ( 2 * eb1 ) ] = sc * c21; B[ pw + ( 3 * eb1 ) ] = sc * c31;
				pw += eb2;
				B[ pw ] = sc * c02; B[ pw + eb1 ] = sc * c12; B[ pw + ( 2 * eb1 ) ] = sc * c22; B[ pw + ( 3 * eb1 ) ] = sc * c32;
				pw += eb2;
				B[ pw ] = sc * c03; B[ pw + eb1 ] = sc * c13; B[ pw + ( 2 * eb1 ) ] = sc * c23; B[ pw + ( 3 * eb1 ) ] = sc * c33;
			}
			// Edge columns [nb4, nc): 4x1 kernel.
			for ( j = nb4; j < nc; j++ ) {
				pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
				b00 = sb * B[ pb ]; b10 = sb * B[ pb + eb1 ]; b20 = sb * B[ pb + ( 2 * eb1 ) ]; b30 = sb * B[ pb + ( 3 * eb1 ) ];
				c00 = d0 * b00; c00 += t01 * b10; c00 += t02 * b20; c00 += t03 * b30;
				c10 = d1 * b10; c10 += t12 * b20; c10 += t13 * b30;
				c20 = d2 * b20; c20 += t23 * b30;
				c30 = d3 * b30;
				pa0 = px;
				pa1 = pa0 + xs1;
				pa2 = pa1 + xs1;
				pa3 = pa2 + xs1;
				pb0 = offsetB + ( ( i0 + 4 ) * eb1 ) + ( j * eb2 );
				for ( l = 0; l < len; l++ ) {
					e0 = sb * B[ pb0 ];
					c00 += ( sx * X[ pa0 ] ) * e0; c10 += ( sx * X[ pa1 ] ) * e0; c20 += ( sx * X[ pa2 ] ) * e0; c30 += ( sx * X[ pa3 ] ) * e0;
					pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
					pb0 += eb1;
				}
				if ( zmode !== 0 ) {
					// A zero result may carry a sign that the reference's zero skips decide: recompute it with the skips.
					if ( c00 === 0.0 ) {
						c00 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j );
					}
					if ( c10 === 0.0 ) {
						c10 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j );
					}
					if ( c20 === 0.0 ) {
						c20 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j );
					}
					if ( c30 === 0.0 ) {
						c30 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j );
					}
				}
				B[ pb ] = sc * c00; B[ pb + eb1 ] = sc * c10; B[ pb + ( 2 * eb1 ) ] = sc * c20; B[ pb + ( 3 * eb1 ) ] = sc * c30;
			}
		}
		// Remainder rows [mb, nr), processed last (tiles above already
		// consumed their old values); each row only reads rows below itself.
		for ( i = mb; i < nr; i++ ) {
			d0 = ( nounit ) ? sa * A[ offsetA + ( i * ( ea1 + ea2 ) ) ] : su;
			for ( j = 0; j < nc; j++ ) {
				pb = offsetB + ( i * eb1 ) + ( j * eb2 );
				temp = d0 * ( sb * B[ pb ] );
				pa = offsetA + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb0 = pb + eb1;
				for ( l = i + 1; l < nr; l++ ) {
					temp += ( sa * A[ pa ] ) * ( sb * B[ pb0 ] );
					pa += ea2;
					pb0 += eb1;
				}
				if ( zmode !== 0 && temp === 0.0 ) {
					temp = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i, j );
				}
				B[ pb ] = sc * temp;
			}
		}
		return B;
	}
	// Lower: bottom-up. The sums run descending or ascending (see above).
	sta = ( desc ) ? -ea2 : ea2;
	stb = ( desc ) ? -eb1 : eb1;

	// Remainder rows [mb, nr) go first (descending); each reads only rows
	// above itself, which are still old.
	for ( i = nr - 1; i >= mb; i-- ) {
		d0 = ( nounit ) ? sa * A[ offsetA + ( i * ( ea1 + ea2 ) ) ] : su;
		for ( j = 0; j < nc; j++ ) {
			pb = offsetB + ( i * eb1 ) + ( j * eb2 );
			temp = d0 * ( sb * B[ pb ] );
			if ( desc ) {
				pa = offsetA + ( i * ea1 ) + ( ( i - 1 ) * ea2 );
				pb0 = offsetB + ( ( i - 1 ) * eb1 ) + ( j * eb2 );
			} else {
				pa = offsetA + ( i * ea1 );
				pb0 = offsetB + ( j * eb2 );
			}
			for ( l = 0; l < i; l++ ) {
				temp += ( sa * A[ pa ] ) * ( sb * B[ pb0 ] );
				pa += sta;
				pb0 += stb;
			}
			if ( zmode !== 0 && temp === 0.0 ) {
				temp = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i, j );
			}
			B[ pb ] = sc * temp;
		}
	}
	for ( i0 = mb - 4; i0 >= 0; i0 -= 4 ) {
		// Load the mirrored 4x4 triangular corner of A at (i0, i0):
		// here t01 = A(i0+1, i0), t02 = A(i0+2, i0), t12 = A(i0+2, i0+1), ...
		pd = offsetA + ( i0 * ea1 ) + ( i0 * ea2 );
		t01 = sa * A[ pd + ea1 ];
		t02 = sa * A[ pd + ( 2 * ea1 ) ];
		t03 = sa * A[ pd + ( 3 * ea1 ) ];
		t12 = sa * A[ pd + ( 2 * ea1 ) + ea2 ];
		t13 = sa * A[ pd + ( 3 * ea1 ) + ea2 ];
		t23 = sa * A[ pd + ( 3 * ea1 ) + ( 2 * ea2 ) ];
		if ( nounit ) {
			d0 = sa * A[ pd ];
			d1 = sa * A[ pd + ea1 + ea2 ];
			d2 = sa * A[ pd + ( 2 * ( ea1 + ea2 ) ) ];
			d3 = sa * A[ pd + ( 3 * ( ea1 + ea2 ) ) ];
		} else {
			d0 = su;
			d1 = su;
			d2 = su;
			d3 = su;
		}
		// First l of the uniform part (rows l < i0), and its operand as in the upper case:
		n4 = ( desc ) ? i0 - 1 : 0;
		len = i0;
		X = A;
		px = offsetA + ( i0 * ea1 ) + ( n4 * ea2 );
		xs1 = ea1;
		xs2 = sta;
		sx = 1.0;
		if ( sa !== 1.0 ) {
			if ( len <= KS ) {
				stripScale( len, sa, A, ea1, sta, px );
				X = PS;
				px = 0;
				xs1 = 1;
				xs2 = 4;
			} else {
				sx = sa;
			}
		}
		for ( j = 0; j < nb4; j += 4 ) {
			pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
			pw = pb;
			b00 = sb * B[ pw ]; b10 = sb * B[ pw + eb1 ]; b20 = sb * B[ pw + ( 2 * eb1 ) ]; b30 = sb * B[ pw + ( 3 * eb1 ) ];
			pw += eb2;
			b01 = sb * B[ pw ]; b11 = sb * B[ pw + eb1 ]; b21 = sb * B[ pw + ( 2 * eb1 ) ]; b31 = sb * B[ pw + ( 3 * eb1 ) ];
			pw += eb2;
			b02 = sb * B[ pw ]; b12 = sb * B[ pw + eb1 ]; b22 = sb * B[ pw + ( 2 * eb1 ) ]; b32 = sb * B[ pw + ( 3 * eb1 ) ];
			pw += eb2;
			b03 = sb * B[ pw ]; b13 = sb * B[ pw + eb1 ]; b23 = sb * B[ pw + ( 2 * eb1 ) ]; b33 = sb * B[ pw + ( 3 * eb1 ) ];

			// Diagonal term first; descending sums take the corner next (nearest l first):
			c00 = d0 * b00; c01 = d0 * b01; c02 = d0 * b02; c03 = d0 * b03;
			c10 = d1 * b10; c11 = d1 * b11; c12 = d1 * b12; c13 = d1 * b13;
			c20 = d2 * b20; c21 = d2 * b21; c22 = d2 * b22; c23 = d2 * b23;
			c30 = d3 * b30; c31 = d3 * b31; c32 = d3 * b32; c33 = d3 * b33;
			if ( desc ) {
				c10 += t01 * b00; c11 += t01 * b01; c12 += t01 * b02; c13 += t01 * b03;
				c20 += t12 * b10; c21 += t12 * b11; c22 += t12 * b12; c23 += t12 * b13;
				c20 += t02 * b00; c21 += t02 * b01; c22 += t02 * b02; c23 += t02 * b03;
				c30 += t23 * b20; c31 += t23 * b21; c32 += t23 * b22; c33 += t23 * b23;
				c30 += t13 * b10; c31 += t13 * b11; c32 += t13 * b12; c33 += t13 * b13;
				c30 += t03 * b00; c31 += t03 * b01; c32 += t03 * b02; c33 += t03 * b03;
			}
			// Uniform part: rows l < i0 of X are not yet overwritten.
			pa0 = px;
			pa1 = pa0 + xs1;
			pa2 = pa1 + xs1;
			pa3 = pa2 + xs1;
			pb0 = offsetB + ( n4 * eb1 ) + ( j * eb2 );
			pb1 = pb0 + eb2;
			pb2 = pb1 + eb2;
			pb3 = pb2 + eb2;
			if ( sx === 1.0 && sb === 1.0 ) {
				for ( l = 0; l < len; l++ ) {
					a0 = X[ pa0 ]; a1 = X[ pa1 ]; a2 = X[ pa2 ]; a3 = X[ pa3 ];
					e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
					c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
					c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
					c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
					c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
					pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
					pb0 += stb; pb1 += stb; pb2 += stb; pb3 += stb;
				}
			} else if ( sx === 1.0 ) {
				for ( l = 0; l < len; l++ ) {
					a0 = X[ pa0 ]; a1 = X[ pa1 ]; a2 = X[ pa2 ]; a3 = X[ pa3 ];
					e0 = sb * B[ pb0 ]; e1 = sb * B[ pb1 ]; e2 = sb * B[ pb2 ]; e3 = sb * B[ pb3 ];
					c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
					c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
					c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
					c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
					pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
					pb0 += stb; pb1 += stb; pb2 += stb; pb3 += stb;
				}
			} else {
				for ( l = 0; l < len; l++ ) {
					a0 = sx * X[ pa0 ]; a1 = sx * X[ pa1 ]; a2 = sx * X[ pa2 ]; a3 = sx * X[ pa3 ];
					e0 = B[ pb0 ]; e1 = B[ pb1 ]; e2 = B[ pb2 ]; e3 = B[ pb3 ];
					c00 += a0 * e0; c10 += a1 * e0; c20 += a2 * e0; c30 += a3 * e0;
					c01 += a0 * e1; c11 += a1 * e1; c21 += a2 * e1; c31 += a3 * e1;
					c02 += a0 * e2; c12 += a1 * e2; c22 += a2 * e2; c32 += a3 * e2;
					c03 += a0 * e3; c13 += a1 * e3; c23 += a2 * e3; c33 += a3 * e3;
					pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
					pb0 += stb; pb1 += stb; pb2 += stb; pb3 += stb;
				}
			}
			// Ascending sums take the corner last:
			if ( !desc ) {
				c10 += t01 * b00; c11 += t01 * b01; c12 += t01 * b02; c13 += t01 * b03;
				c20 += t02 * b00; c21 += t02 * b01; c22 += t02 * b02; c23 += t02 * b03;
				c20 += t12 * b10; c21 += t12 * b11; c22 += t12 * b12; c23 += t12 * b13;
				c30 += t03 * b00; c31 += t03 * b01; c32 += t03 * b02; c33 += t03 * b03;
				c30 += t13 * b10; c31 += t13 * b11; c32 += t13 * b12; c33 += t13 * b13;
				c30 += t23 * b20; c31 += t23 * b21; c32 += t23 * b22; c33 += t23 * b23;
			}
			if ( zmode !== 0 ) {
				// A zero result may carry a sign that the reference's zero skips decide: recompute it with the skips.
				if ( c00 === 0.0 ) {
					c00 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j );
				}
				if ( c10 === 0.0 ) {
					c10 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j );
				}
				if ( c20 === 0.0 ) {
					c20 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j );
				}
				if ( c30 === 0.0 ) {
					c30 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j );
				}
				if ( c01 === 0.0 ) {
					c01 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 1 );
				}
				if ( c11 === 0.0 ) {
					c11 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 1 );
				}
				if ( c21 === 0.0 ) {
					c21 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 1 );
				}
				if ( c31 === 0.0 ) {
					c31 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 1 );
				}
				if ( c02 === 0.0 ) {
					c02 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 2 );
				}
				if ( c12 === 0.0 ) {
					c12 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 2 );
				}
				if ( c22 === 0.0 ) {
					c22 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 2 );
				}
				if ( c32 === 0.0 ) {
					c32 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 2 );
				}
				if ( c03 === 0.0 ) {
					c03 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j + 3 );
				}
				if ( c13 === 0.0 ) {
					c13 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j + 3 );
				}
				if ( c23 === 0.0 ) {
					c23 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j + 3 );
				}
				if ( c33 === 0.0 ) {
					c33 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j + 3 );
				}
			}
			pw = pb;
			B[ pw ] = sc * c00; B[ pw + eb1 ] = sc * c10; B[ pw + ( 2 * eb1 ) ] = sc * c20; B[ pw + ( 3 * eb1 ) ] = sc * c30;
			pw += eb2;
			B[ pw ] = sc * c01; B[ pw + eb1 ] = sc * c11; B[ pw + ( 2 * eb1 ) ] = sc * c21; B[ pw + ( 3 * eb1 ) ] = sc * c31;
			pw += eb2;
			B[ pw ] = sc * c02; B[ pw + eb1 ] = sc * c12; B[ pw + ( 2 * eb1 ) ] = sc * c22; B[ pw + ( 3 * eb1 ) ] = sc * c32;
			pw += eb2;
			B[ pw ] = sc * c03; B[ pw + eb1 ] = sc * c13; B[ pw + ( 2 * eb1 ) ] = sc * c23; B[ pw + ( 3 * eb1 ) ] = sc * c33;
		}
		// Edge columns [nb4, nc): 4x1 kernel.
		for ( j = nb4; j < nc; j++ ) {
			pb = offsetB + ( i0 * eb1 ) + ( j * eb2 );
			b00 = sb * B[ pb ]; b10 = sb * B[ pb + eb1 ]; b20 = sb * B[ pb + ( 2 * eb1 ) ]; b30 = sb * B[ pb + ( 3 * eb1 ) ];
			c00 = d0 * b00; c10 = d1 * b10; c20 = d2 * b20; c30 = d3 * b30;
			if ( desc ) {
				c10 += t01 * b00;
				c20 += t12 * b10; c20 += t02 * b00;
				c30 += t23 * b20; c30 += t13 * b10; c30 += t03 * b00;
			}
			pa0 = px;
			pa1 = pa0 + xs1;
			pa2 = pa1 + xs1;
			pa3 = pa2 + xs1;
			pb0 = offsetB + ( n4 * eb1 ) + ( j * eb2 );
			for ( l = 0; l < len; l++ ) {
				e0 = sb * B[ pb0 ];
				c00 += ( sx * X[ pa0 ] ) * e0; c10 += ( sx * X[ pa1 ] ) * e0; c20 += ( sx * X[ pa2 ] ) * e0; c30 += ( sx * X[ pa3 ] ) * e0;
				pa0 += xs2; pa1 += xs2; pa2 += xs2; pa3 += xs2;
				pb0 += stb;
			}
			if ( !desc ) {
				c10 += t01 * b00;
				c20 += t02 * b00; c20 += t12 * b10;
				c30 += t03 * b00; c30 += t13 * b10; c30 += t23 * b20;
			}
			if ( zmode !== 0 ) {
				// A zero result may carry a sign that the reference's zero skips decide: recompute it with the skips.
				if ( c00 === 0.0 ) {
					c00 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0, j );
				}
				if ( c10 === 0.0 ) {
					c10 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 1, j );
				}
				if ( c20 === 0.0 ) {
					c20 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 2, j );
				}
				if ( c30 === 0.0 ) {
					c30 = refEntry( zmode, sb, flip, sa, su, nounit, eup, desc, nr, A, ea1, ea2, offsetA, B, eb1, eb2, offsetB, i0 + 3, j );
				}
			}
			B[ pb ] = sc * c00; B[ pb + eb1 ] = sc * c10; B[ pb + ( 2 * eb1 ) ] = sc * c20; B[ pb + ( 3 * eb1 ) ] = sc * c30;
		}
	}
	return B;
}


// EXPORTS //

export default dtrmm;
