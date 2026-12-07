/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-len, max-lines-per-function, max-params, max-statements */

// FUNCTIONS //

/**
* Returns whether the diagonal of a folded triangular matrix holds a zero, an Inf or a NaN.
*
* @private
* @param {NonNegativeInteger} MM - order of the triangle
* @param {Float64Array} A - matrix
* @param {integer} ea1 - row stride of the folded triangle
* @param {integer} ea2 - column stride of the folded triangle
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry
* @returns {boolean} boolean
*/
function badDiagonal( MM, A, ea1, ea2, oa ) {
	let pa = oa;
	let a;
	let i;
	for ( i = 0; i < MM; i++ ) {
		a = A[ pa ];
		if ( a === 0.0 || a - a !== 0.0 ) {
			return true;
		}
		pa += ea1 + ea2;
	}
	return false;
}

/**
* Classifies the strict triangle of a folded triangular matrix.
*
* ## Notes
*
* -   `T[i,k] = A[oa + i*ea1 + k*ea2]` is the `MM`-by-`MM` upper-triangular folded operator.
* -   Returns `2` when the strict triangle holds an Inf or NaN; else `1` when it holds a zero; else `0`.
*
* @private
* @param {NonNegativeInteger} MM - order of the triangle
* @param {Float64Array} A - matrix
* @param {integer} ea1 - row stride of the folded triangle
* @param {integer} ea2 - column stride of the folded triangle
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry
* @returns {integer} `2`, `1` or `0`
*/
function triangleState( MM, A, ea1, ea2, oa ) {
	let zero = 0;
	let pa;
	let a;
	let i;
	let k;
	for ( k = 1; k < MM; k++ ) {
		pa = oa + ( k * ea2 );
		for ( i = 0; i < k; i++ ) {
			a = A[ pa ];
			if ( a === 0.0 ) {
				zero = 1;
			} else if ( a - a !== 0.0 ) {
				return 2;
			}
			pa += ea1;
		}
	}
	return zero;
}

/**
* Returns whether the strict triangle of a folded triangular matrix may hold an exact zero.
*
* ## Notes
*
* -   Sums `0/a` along the contiguous direction with four independent accumulators: each term is a signed zero, or a
*     NaN exactly when `a` is a zero or a NaN, so the answer does not depend on the order of the sum. A NaN also
*     answers `true`: that only sends the caller on to check `B`.
*
* @private
* @param {NonNegativeInteger} MM - order of the triangle
* @param {Float64Array} A - matrix
* @param {integer} ea1 - row stride of the folded triangle
* @param {integer} ea2 - column stride of the folded triangle
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry
* @returns {boolean} boolean
*/
function strictMayHaveZero( MM, A, ea1, ea2, oa ) {
	let s0 = 0.0;
	let s1 = 0.0;
	let s2 = 0.0;
	let s3 = 0.0;
	let pa;
	let st;
	let i;
	let k;
	if ( Math.abs( ea1 ) <= Math.abs( ea2 ) ) {
		// Column k holds rows [0, k), contiguous along ea1:
		st = ea1;
		for ( k = 1; k < MM; k++ ) {
			pa = oa + ( k * ea2 );
			for ( i = 3; i < k; i += 4 ) {
				s0 += 0.0 / A[ pa ];
				s1 += 0.0 / A[ pa + st ];
				s2 += 0.0 / A[ pa + ( 2 * st ) ];
				s3 += 0.0 / A[ pa + ( 3 * st ) ];
				pa += 4 * st;
			}
			for ( i -= 3; i < k; i++ ) {
				s0 += 0.0 / A[ pa ];
				pa += st;
			}
		}
	} else {
		// Row i holds columns (i, MM), contiguous along ea2:
		st = ea2;
		for ( i = MM - 2; i >= 0; i-- ) {
			pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
			for ( k = i + 4; k < MM; k += 4 ) {
				s0 += 0.0 / A[ pa ];
				s1 += 0.0 / A[ pa + st ];
				s2 += 0.0 / A[ pa + ( 2 * st ) ];
				s3 += 0.0 / A[ pa + ( 3 * st ) ];
				pa += 4 * st;
			}
			for ( k -= 3; k < MM; k++ ) {
				s0 += 0.0 / A[ pa ];
				pa += st;
			}
		}
	}
	s0 += s1 + s2 + s3;
	return ( s0 - s0 !== 0.0 );
}

/**
* Returns whether a matrix may hold an Inf or NaN.
*
* ## Notes
*
* -   Sums `0*x` along the contiguous direction with four independent accumulators: each term is a signed zero, or a
*     NaN exactly when `x` is an Inf or a NaN, so the answer does not depend on the order of the sum.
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
* Copies `MM`-by-`w` entries between a strided matrix and a contiguous buffer.
*
* @private
* @param {boolean} save - `true` copies the matrix into the buffer, `false` the buffer back into the matrix
* @param {NonNegativeInteger} MM - number of rows
* @param {NonNegativeInteger} w - number of columns
* @param {Float64Array} X - matrix
* @param {integer} sx1 - stride of the first dimension of X
* @param {integer} sx2 - stride of the second dimension of X
* @param {NonNegativeInteger} ox - index offset for X
* @param {Float64Array} buf - buffer of at least `MM*w` entries
*/
function copyBlock( save, MM, w, X, sx1, sx2, ox, buf ) {
	let px;
	let i;
	let j;
	for ( j = 0; j < w; j++ ) {
		px = ox + ( j * sx2 );
		for ( i = 0; i < MM; i++ ) {
			if ( save ) {
				buf[ ( j * MM ) + i ] = X[ px ];
			} else {
				X[ px ] = buf[ ( j * MM ) + i ];
			}
			px += sx1;
		}
	}
}

/**
* Solves op(A)·X = α·B or X·op(A) = α·B in the reference's order, with its zero skips (`IF (B(K,J).NE.ZERO)`,
* `IF (A(K,J).NE.ZERO)`).
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} transa - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {PositiveInteger} M - number of rows of B
* @param {PositiveInteger} N - number of columns of B
* @param {number} alpha - nonzero scalar multiplier for B
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input/output matrix (overwritten with X)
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
			// Solve A*X = alpha*B
			if ( upper ) {
				// Left, Upper, No-transpose
				for ( j = 0; j < N; j++ ) {
					if ( alpha !== 1.0 ) {
						ib = offsetB + (j * sb2);
						for ( i = 0; i < M; i++ ) {
							B[ ib ] *= alpha;
							ib += sb1;
						}
					}
					for ( k = M - 1; k >= 0; k-- ) {
						ib = offsetB + (k * sb1) + (j * sb2);
						if ( B[ ib ] !== 0.0 ) {
							if ( nounit ) {
								B[ ib ] /= A[ offsetA + (k * sa1) + (k * sa2) ];
							}
							ia = offsetA + (k * sa2);
							for ( i = 0; i < k; i++ ) {
								B[ offsetB + (i * sb1) + (j * sb2) ] -= B[ ib ] * A[ ia ];
								ia += sa1;
							}
						}
					}
				}
			} else {
				// Left, Lower, No-transpose
				for ( j = 0; j < N; j++ ) {
					if ( alpha !== 1.0 ) {
						ib = offsetB + (j * sb2);
						for ( i = 0; i < M; i++ ) {
							B[ ib ] *= alpha;
							ib += sb1;
						}
					}
					for ( k = 0; k < M; k++ ) {
						ib = offsetB + (k * sb1) + (j * sb2);
						if ( B[ ib ] !== 0.0 ) {
							if ( nounit ) {
								B[ ib ] /= A[ offsetA + (k * sa1) + (k * sa2) ];
							}
							for ( i = k + 1; i < M; i++ ) {
								B[ offsetB + (i * sb1) + (j * sb2) ] -= B[ ib ] * A[ offsetA + (i * sa1) + (k * sa2) ];
							}
						}
					}
				}
			}
		} else if ( upper ) {
			// Solve A^T*X = alpha*B, Left, Upper, Transpose
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					temp = alpha * B[ offsetB + (i * sb1) + (j * sb2) ];
					ia = offsetA + (i * sa2);
					for ( k = 0; k < i; k++ ) {
						temp -= A[ ia ] * B[ offsetB + (k * sb1) + (j * sb2) ];
						ia += sa1;
					}
					if ( nounit ) {
						temp /= A[ offsetA + (i * sa1) + (i * sa2) ];
					}
					B[ offsetB + (i * sb1) + (j * sb2) ] = temp;
				}
			}
		} else {
			// Solve A^T*X = alpha*B, Left, Lower, Transpose
			for ( j = 0; j < N; j++ ) {
				for ( i = M - 1; i >= 0; i-- ) {
					temp = alpha * B[ offsetB + (i * sb1) + (j * sb2) ];
					for ( k = i + 1; k < M; k++ ) {
						temp -= A[ offsetA + (k * sa1) + (i * sa2) ] * B[ offsetB + (k * sb1) + (j * sb2) ];
					}
					if ( nounit ) {
						temp /= A[ offsetA + (i * sa1) + (i * sa2) ];
					}
					B[ offsetB + (i * sb1) + (j * sb2) ] = temp;
				}
			}
		}
	} else if ( transa === 'no-transpose' ) {
		// Solve X*A = alpha*B
		if ( upper ) {
			// Right, Upper, No-transpose
			for ( j = 0; j < N; j++ ) {
				if ( alpha !== 1.0 ) {
					ib = offsetB + (j * sb2);
					for ( i = 0; i < M; i++ ) {
						B[ ib ] *= alpha;
						ib += sb1;
					}
				}
				for ( k = 0; k < j; k++ ) {
					if ( A[ offsetA + (k * sa1) + (j * sa2) ] !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							B[ offsetB + (i * sb1) + (j * sb2) ] -= A[ offsetA + (k * sa1) + (j * sa2) ] * B[ offsetB + (i * sb1) + (k * sb2) ];
						}
					}
				}
				if ( nounit ) {
					temp = 1.0 / A[ offsetA + (j * sa1) + (j * sa2) ];
					ib = offsetB + (j * sb2);
					for ( i = 0; i < M; i++ ) {
						B[ ib ] *= temp;
						ib += sb1;
					}
				}
			}
		} else {
			// Right, Lower, No-transpose
			for ( j = N - 1; j >= 0; j-- ) {
				if ( alpha !== 1.0 ) {
					ib = offsetB + (j * sb2);
					for ( i = 0; i < M; i++ ) {
						B[ ib ] *= alpha;
						ib += sb1;
					}
				}
				for ( k = j + 1; k < N; k++ ) {
					if ( A[ offsetA + (k * sa1) + (j * sa2) ] !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							B[ offsetB + (i * sb1) + (j * sb2) ] -= A[ offsetA + (k * sa1) + (j * sa2) ] * B[ offsetB + (i * sb1) + (k * sb2) ];
						}
					}
				}
				if ( nounit ) {
					temp = 1.0 / A[ offsetA + (j * sa1) + (j * sa2) ];
					ib = offsetB + (j * sb2);
					for ( i = 0; i < M; i++ ) {
						B[ ib ] *= temp;
						ib += sb1;
					}
				}
			}
		}
	} else if ( upper ) {
		// Solve X*A^T = alpha*B, Right, Upper, Transpose
		for ( k = N - 1; k >= 0; k-- ) {
			if ( nounit ) {
				temp = 1.0 / A[ offsetA + (k * sa1) + (k * sa2) ];
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
			}
			for ( j = 0; j < k; j++ ) {
				if ( A[ offsetA + (j * sa1) + (k * sa2) ] !== 0.0 ) {
					temp = A[ offsetA + (j * sa1) + (k * sa2) ];
					for ( i = 0; i < M; i++ ) {
						B[ offsetB + (i * sb1) + (j * sb2) ] -= temp * B[ offsetB + (i * sb1) + (k * sb2) ];
					}
				}
			}
			if ( alpha !== 1.0 ) {
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= alpha;
					ib += sb1;
				}
			}
		}
	} else {
		// Solve X*A^T = alpha*B, Right, Lower, Transpose
		for ( k = 0; k < N; k++ ) {
			if ( nounit ) {
				temp = 1.0 / A[ offsetA + (k * sa1) + (k * sa2) ];
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= temp;
					ib += sb1;
				}
			}
			for ( j = k + 1; j < N; j++ ) {
				if ( A[ offsetA + (j * sa1) + (k * sa2) ] !== 0.0 ) {
					temp = A[ offsetA + (j * sa1) + (k * sa2) ];
					for ( i = 0; i < M; i++ ) {
						B[ offsetB + (i * sb1) + (j * sb2) ] -= temp * B[ offsetB + (i * sb1) + (k * sb2) ];
					}
				}
			}
			if ( alpha !== 1.0 ) {
				ib = offsetB + (k * sb2);
				for ( i = 0; i < M; i++ ) {
					B[ ib ] *= alpha;
					ib += sb1;
				}
			}
		}
	}
	return B;
}


// VARIABLES //

// Saved input of the first column block solved (ticket 0156); grows on demand:
let SAVE = new Float64Array( 64 );


// MAIN //

/**
* Solves one of the matrix equations op(A)·X = α·B, or X·op(A) = α·B.
*
* ## Notes
*
* -   Blocked substitution with a 4×4 register-tiled update kernel. All eight
*     (side, uplo, transa) structural combinations are folded into a single
*     upper-triangular backward-substitution kernel via effective strides:
*     `side='right'` transposes the whole problem (X*op(A) = alpha*B is
*     op(A)^T*X^T = alpha*B^T), `transa` swaps A's strides, and an effectively
*     lower-triangular system is index-reversed into an upper one by negating
*     strides and shifting offsets. Rows are solved in 4-row blocks from the
*     bottom up; for each block and each group of 4 columns of B the update
*     sum over already-solved rows is accumulated dgemm-style in 16 scalar
*     registers, then the 4×4 triangular corner is solved in reference order
*     (dividing by the diagonal, honoring `diag`).
* -   This is a pure reordering of the reference recurrence (backward-error
*     verification tier; see docs/optimization-policy.md). The unit diagonal
*     is never read when `diag='unit'`; only the stored triangle is read.
* -   Speedup vs the reference kernel: ~3.3-4.2× for col-major cases and
*     ~7-10.6× row-major at n>=256 (~5.2-5.4 GF/s vs the shipped dgemm's
*     8.2-8.8 GF/s roofline). See bench/dtrsm-opt/ for the full study.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'` (upper or lower triangular)
* @param {TransposeOperation} transa - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {number} alpha - scalar multiplier for B
* @param {Float64Array} A - triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input/output matrix (overwritten with X)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @returns {Float64Array} `B`
*/
function dtrsm( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ) {
	// 16 register accumulators declared first — V8 register allocation is
	// Sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, eupper, ea1, ea2, eb1, eb2, oa, ob, MM, NN, u01, u02, u03;
	let u12, u13, u23, d0 = NaN, d1 = NaN, d2 = NaN, d3 = NaN, x0, x1, x2, x3, a0, a1, a2, a3, b0, b1;
	let b2, b3, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, t0, t1, t2, t3, pa, pb;
	let pk, pl, kl, i0, i, j, l, verified;

	if ( M === 0 || N === 0 ) {
		return B;
	}

	// When alpha is zero, set B to zero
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

	// Fold the eight (side, uplo, transa) combinations into one triangular
	// solve T*X = alpha*B' with T = A[oa + i*ea1 + k*ea2] (MM×MM) and
	// B' = B[ob + i*eb1 + j*eb2] (MM×NN):
	if ( side === 'left' ) {
		MM = M;
		NN = N;
		eb1 = strideB1;
		eb2 = strideB2;
		if ( transa === 'no-transpose' ) {
			ea1 = strideA1;
			ea2 = strideA2;
			eupper = ( uplo === 'upper' );
		} else {
			ea1 = strideA2;
			ea2 = strideA1;
			eupper = ( uplo !== 'upper' );
		}
	} else {
		// X*op(A) = alpha*B  <=>  op(A)^T * X^T = alpha * B^T
		MM = N;
		NN = M;
		eb1 = strideB2;
		eb2 = strideB1;
		if ( transa === 'no-transpose' ) {
			ea1 = strideA2;
			ea2 = strideA1;
			eupper = ( uplo !== 'upper' );
		} else {
			ea1 = strideA1;
			ea2 = strideA2;
			eupper = ( uplo === 'upper' );
		}
	}
	oa = offsetA;
	ob = offsetB;
	const rem = MM % 4;
	const nb = NN - ( NN % 4 );
	if ( !eupper ) {
		// Reverse row and column order to turn the lower-triangular system
		// into an upper-triangular one (pure index relabeling):
		oa += ( MM - 1 ) * ( ea1 + ea2 );
		ea1 = -ea1;
		ea2 = -ea2;
		ob += ( MM - 1 ) * eb1;
		eb1 = -eb1;
	}

	// Zero skips (ticket 0156): the reference skips an update whose multiplier
	// is zero (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the
	// division by the diagonal inside the skip; `IF (A(K,J).NE.ZERO)` on the
	// right). The tiled path below multiplies anyway, which changes the result
	// only when the other factor is an Inf or NaN (0*Inf = NaN) or a skipped
	// division is 0/0. Such calls run the reference order instead:
	//
	// -   a non-finite alpha, or (non-unit) a zero, Inf or NaN on A's diagonal;
	// -   on the right, a zero in A's strict triangle next to an Inf or NaN in B;
	// -   an Inf or NaN in A's strict triangle. The first column block solved
	//     reads all of it and any such value reaches its result (with the
	//     diagonal finite and nonzero, nothing turns an Inf or NaN back into
	//     a finite value), so the block's input is saved and its result
	//     checked: only a non-finite result costs the scan of A (and a restore
	//     of the block). A triangle of order below 16 is scanned up front
	//     instead.
	if ( alpha - alpha !== 0.0 || ( nounit && badDiagonal( MM, A, ea1, ea2, oa ) ) ) {
		return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
	}
	verified = true;
	if ( MM < 16 ) {
		// Small triangle: scanning it costs less than saving a block.
		kl = triangleState( MM, A, ea1, ea2, oa );
		if ( kl === 2 || ( kl === 1 && side !== 'left' && hasNonFinite( M, N, B, strideB1, strideB2, offsetB ) ) ) { // eslint-disable-line max-len
			return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		}
	} else {
		if ( side !== 'left' && strictMayHaveZero( MM, A, ea1, ea2, oa ) && hasNonFinite( M, N, B, strideB1, strideB2, offsetB ) ) { // eslint-disable-line max-len
			return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		}
		kl = ( nb > 0 ) ? 4 : 1;
		if ( SAVE.length < MM * kl ) {
			SAVE = new Float64Array( MM * kl );
		}
		copyBlock( true, MM, kl, B, eb1, eb2, ob, SAVE );
		verified = false;
	}

	// Backward substitution on the upper-triangular system: solve rows in
	// 4-row blocks from the bottom up; rows [0, rem) are the scalar remainder.

	for ( j = 0; j < nb; j += 4 ) {
		for ( i0 = MM - 4; i0 >= rem; i0 -= 4 ) {
			// Accumulate the update sum over already-solved rows below the
			// block with a dgemm-style 4×4 register tile:
			c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
			c01 = 0.0; c11 = 0.0; c21 = 0.0; c31 = 0.0;
			c02 = 0.0; c12 = 0.0; c22 = 0.0; c32 = 0.0;
			c03 = 0.0; c13 = 0.0; c23 = 0.0; c33 = 0.0;

			kl = MM - i0 - 4;
			pa0 = oa + ( i0 * ea1 ) + ( ( i0 + 4 ) * ea2 );
			pa1 = pa0 + ea1;
			pa2 = pa1 + ea1;
			pa3 = pa2 + ea1;
			pb0 = ob + ( ( i0 + 4 ) * eb1 ) + ( j * eb2 );
			pb1 = pb0 + eb2;
			pb2 = pb1 + eb2;
			pb3 = pb2 + eb2;

			for ( l = 0; l < kl; l++ ) {
				pk = l * ea2;
				a0 = A[ pa0 + pk ]; a1 = A[ pa1 + pk ]; a2 = A[ pa2 + pk ]; a3 = A[ pa3 + pk ];
				pl = l * eb1;
				b0 = B[ pb0 + pl ]; b1 = B[ pb1 + pl ]; b2 = B[ pb2 + pl ]; b3 = B[ pb3 + pl ];
				c00 += a0 * b0; c10 += a1 * b0; c20 += a2 * b0; c30 += a3 * b0;
				c01 += a0 * b1; c11 += a1 * b1; c21 += a2 * b1; c31 += a3 * b1;
				c02 += a0 * b2; c12 += a1 * b2; c22 += a2 * b2; c32 += a3 * b2;
				c03 += a0 * b3; c13 += a1 * b3; c23 += a2 * b3; c33 += a3 * b3;
			}

			// Solve the 4×4 upper-triangular diagonal corner in reference
			// order (bottom row first, dividing by the diagonal):
			pa = oa + ( i0 * ea1 ) + ( i0 * ea2 );
			u01 = A[ pa + ea2 ];
			u02 = A[ pa + ( 2 * ea2 ) ];
			u03 = A[ pa + ( 3 * ea2 ) ];
			u12 = A[ pa + ea1 + ( 2 * ea2 ) ];
			u13 = A[ pa + ea1 + ( 3 * ea2 ) ];
			u23 = A[ pa + ( 2 * ea1 ) + ( 3 * ea2 ) ];
			if ( nounit ) {
				d0 = A[ pa ];
				d1 = A[ pa + ea1 + ea2 ];
				d2 = A[ pa + ( 2 * ( ea1 + ea2 ) ) ];
				d3 = A[ pa + ( 3 * ( ea1 + ea2 ) ) ];
			}
			pb = ob + ( i0 * eb1 ) + ( j * eb2 );

			x3 = ( alpha * B[ pb + ( 3 * eb1 ) ] ) - c30;
			if ( nounit ) { x3 /= d3; }
			x2 = ( alpha * B[ pb + ( 2 * eb1 ) ] ) - c20 - ( u23 * x3 );
			if ( nounit ) { x2 /= d2; }
			x1 = ( alpha * B[ pb + eb1 ] ) - c10 - ( u12 * x2 ) - ( u13 * x3 );
			if ( nounit ) { x1 /= d1; }
			x0 = ( alpha * B[ pb ] ) - c00 - ( u01 * x1 ) - ( u02 * x2 ) - ( u03 * x3 );
			if ( nounit ) { x0 /= d0; }
			B[ pb ] = x0; B[ pb + eb1 ] = x1; B[ pb + ( 2 * eb1 ) ] = x2; B[ pb + ( 3 * eb1 ) ] = x3;

			pb += eb2;
			x3 = ( alpha * B[ pb + ( 3 * eb1 ) ] ) - c31;
			if ( nounit ) { x3 /= d3; }
			x2 = ( alpha * B[ pb + ( 2 * eb1 ) ] ) - c21 - ( u23 * x3 );
			if ( nounit ) { x2 /= d2; }
			x1 = ( alpha * B[ pb + eb1 ] ) - c11 - ( u12 * x2 ) - ( u13 * x3 );
			if ( nounit ) { x1 /= d1; }
			x0 = ( alpha * B[ pb ] ) - c01 - ( u01 * x1 ) - ( u02 * x2 ) - ( u03 * x3 );
			if ( nounit ) { x0 /= d0; }
			B[ pb ] = x0; B[ pb + eb1 ] = x1; B[ pb + ( 2 * eb1 ) ] = x2; B[ pb + ( 3 * eb1 ) ] = x3;

			pb += eb2;
			x3 = ( alpha * B[ pb + ( 3 * eb1 ) ] ) - c32;
			if ( nounit ) { x3 /= d3; }
			x2 = ( alpha * B[ pb + ( 2 * eb1 ) ] ) - c22 - ( u23 * x3 );
			if ( nounit ) { x2 /= d2; }
			x1 = ( alpha * B[ pb + eb1 ] ) - c12 - ( u12 * x2 ) - ( u13 * x3 );
			if ( nounit ) { x1 /= d1; }
			x0 = ( alpha * B[ pb ] ) - c02 - ( u01 * x1 ) - ( u02 * x2 ) - ( u03 * x3 );
			if ( nounit ) { x0 /= d0; }
			B[ pb ] = x0; B[ pb + eb1 ] = x1; B[ pb + ( 2 * eb1 ) ] = x2; B[ pb + ( 3 * eb1 ) ] = x3;

			pb += eb2;
			x3 = ( alpha * B[ pb + ( 3 * eb1 ) ] ) - c33;
			if ( nounit ) { x3 /= d3; }
			x2 = ( alpha * B[ pb + ( 2 * eb1 ) ] ) - c23 - ( u23 * x3 );
			if ( nounit ) { x2 /= d2; }
			x1 = ( alpha * B[ pb + eb1 ] ) - c13 - ( u12 * x2 ) - ( u13 * x3 );
			if ( nounit ) { x1 /= d1; }
			x0 = ( alpha * B[ pb ] ) - c03 - ( u01 * x1 ) - ( u02 * x2 ) - ( u03 * x3 );
			if ( nounit ) { x0 /= d0; }
			B[ pb ] = x0; B[ pb + eb1 ] = x1; B[ pb + ( 2 * eb1 ) ] = x2; B[ pb + ( 3 * eb1 ) ] = x3;
		}

		// Scalar remainder rows [0, rem) at the top (1×4 kernel):
		for ( i = rem - 1; i >= 0; i-- ) {
			pb = ob + ( i * eb1 ) + ( j * eb2 );
			t0 = alpha * B[ pb ];
			t1 = alpha * B[ pb + eb2 ];
			t2 = alpha * B[ pb + ( 2 * eb2 ) ];
			t3 = alpha * B[ pb + ( 3 * eb2 ) ];
			pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
			pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
			for ( l = i + 1; l < MM; l++ ) {
				a0 = A[ pa ];
				pa += ea2;
				t0 -= a0 * B[ pb ];
				t1 -= a0 * B[ pb + eb2 ];
				t2 -= a0 * B[ pb + ( 2 * eb2 ) ];
				t3 -= a0 * B[ pb + ( 3 * eb2 ) ];
				pb += eb1;
			}
			if ( nounit ) {
				d0 = A[ oa + ( i * ( ea1 + ea2 ) ) ];
				t0 /= d0;
				t1 /= d0;
				t2 /= d0;
				t3 /= d0;
			}
			pb = ob + ( i * eb1 ) + ( j * eb2 );
			B[ pb ] = t0;
			B[ pb + eb2 ] = t1;
			B[ pb + ( 2 * eb2 ) ] = t2;
			B[ pb + ( 3 * eb2 ) ] = t3;
		}
		if ( !verified ) {
			verified = true;
			if ( hasNonFinite( MM, 4, B, eb1, eb2, ob ) ) {
				copyBlock( false, MM, 4, B, eb1, eb2, ob, SAVE );
				if ( triangleState( MM, A, ea1, ea2, oa ) === 2 ) {
					return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
				}
				j -= 4; // solve the block again, now known to take the tiled path
			}
		}
	}

	// Remainder columns [nb, NN): scalar backward substitution per column
	for ( j = nb; j < NN; j++ ) {
		for ( i = MM - 1; i >= 0; i-- ) {
			t0 = alpha * B[ ob + ( i * eb1 ) + ( j * eb2 ) ];
			pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
			pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
			for ( l = i + 1; l < MM; l++ ) {
				t0 -= A[ pa ] * B[ pb ];
				pa += ea2;
				pb += eb1;
			}
			if ( nounit ) {
				t0 /= A[ oa + ( i * ( ea1 + ea2 ) ) ];
			}
			B[ ob + ( i * eb1 ) + ( j * eb2 ) ] = t0;
		}
		if ( !verified ) {
			verified = true;
			if ( hasNonFinite( MM, 1, B, eb1, eb2, ob ) ) {
				copyBlock( false, MM, 1, B, eb1, eb2, ob, SAVE );
				if ( triangleState( MM, A, ea1, ea2, oa ) === 2 ) {
					return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
				}
				j -= 1; // solve the column again, now known to take the tiled path
			}
		}
	}
	return B;
}


// EXPORTS //

export default dtrsm;
