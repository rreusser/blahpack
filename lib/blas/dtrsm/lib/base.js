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
* Multiplies an `M`-by-`N` matrix by a scalar in place, along its contiguous direction.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {number} alpha - scalar
* @param {Float64Array} X - matrix
* @param {integer} sx1 - stride of the first dimension of X
* @param {integer} sx2 - stride of the second dimension of X
* @param {NonNegativeInteger} ox - index offset for X
*/
function scale( M, N, alpha, X, sx1, sx2, ox ) {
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
		for ( i = 0; i < n0; i++ ) {
			X[ p ] = alpha * X[ p ];
			p += s;
		}
	}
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

/**
* Solves rows `hi-1` down to `lo` of one column of the folded system in the reference's order, with its zero skips.
*
* ## Notes
*
* -   Rows from `hi` on hold their solution and rows `lo` to `hi-1` their input. Row `i` starts from `sb*b`, then
*     subtracts `T(i,l)*x(l)` one term at a time, for `l` from `MM-1` down to `i+1` (`asc` false) or from `i+1` up to
*     `MM-1` (`asc` true), then divides by the diagonal (left) or multiplies by its reciprocal (right).
* -   `zskip` 1 (left, no transpose) skips a term whose `x(l)` is zero and the division of a zero
*     (`IF (B(K,J).NE.ZERO)`); `zskip` 2 (right) skips a term whose `T(i,l)` is zero (`IF (A(K,J).NE.ZERO)`);
*     `zskip` 0 (left, transpose) skips nothing.
* -   With `zskip` 1, a row whose value is nonzero before the division and zero after it (an underflow) stops the
*     solve: the reference tests the value before the division, so that zero is not skipped, which these skips cannot
*     tell. The row is stored and its index returned; the rows below it are left holding their input.
*
* @private
* @param {NonNegativeInteger} lo - first row to solve
* @param {NonNegativeInteger} hi - one past the last row to solve
* @param {NonNegativeInteger} MM - order of the folded triangle
* @param {Float64Array} A - matrix
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry
* @param {integer} ea1 - row stride of the folded triangle
* @param {integer} ea2 - column stride of the folded triangle
* @param {boolean} nounit - whether the diagonal is read
* @param {Float64Array} B - right-hand side
* @param {NonNegativeInteger} pc - index of the column's row 0
* @param {integer} eb1 - row stride of the folded column
* @param {number} sb - multiplier of `b` (`alpha`, or `1`)
* @param {boolean} asc - whether the terms are subtracted nearest the diagonal first
* @param {integer} zskip - zero skip (`0`, `1` or `2`)
* @returns {integer} the row that underflowed to zero, or `-1`
*/
function refRows( lo, hi, MM, A, oa, ea1, ea2, nounit, B, pc, eb1, sb, asc, zskip ) {
	let sa;
	let sx;
	let pa;
	let pb;
	let a;
	let x;
	let t;
	let i;
	let l;
	for ( i = hi - 1; i >= lo; i-- ) {
		t = sb * B[ pc + ( i * eb1 ) ];
		if ( asc ) {
			pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
			pb = pc + ( ( i + 1 ) * eb1 );
			sa = ea2;
			sx = eb1;
		} else {
			pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
			pb = pc + ( ( MM - 1 ) * eb1 );
			sa = -ea2;
			sx = -eb1;
		}
		for ( l = i + 1; l < MM; l++ ) {
			a = A[ pa ];
			x = B[ pb ];
			if ( ( zskip !== 1 || x !== 0.0 ) && ( zskip !== 2 || a !== 0.0 ) ) {
				t -= a * x;
			}
			pa += sa;
			pb += sx;
		}
		if ( nounit ) {
			a = A[ oa + ( i * ( ea1 + ea2 ) ) ];
			if ( zskip === 2 ) {
				t = ( 1.0 / a ) * t;
			} else if ( zskip === 0 || t !== 0.0 ) {
				x = t / a;
				if ( zskip === 1 && x === 0.0 ) {
					B[ pc + ( i * eb1 ) ] = x;
					return i;
				}
				t = x;
			}
		}
		B[ pc + ( i * eb1 ) ] = t;
	}
	return -1;
}

/**
* Finishes one column of the folded system for `side = 'left'`, `transa = 'no-transpose'` with the reference's column sweep.
*
* ## Notes
*
* -   Rows from `fin` on hold their solution and rows below `fin` their input. Each row below `fin` starts from
*     `sb*b` and subtracts `T(r,l)*x(l)` for the solved rows, `l = MM-1` down to `fin`, skipping a zero `x(l)` other
*     than row `u` (a value that underflowed to zero in the division, which the reference does not skip); then, for
*     `k = fin-1` down to `0`, as the reference does (`IF (B(K,J).NE.ZERO)`), a nonzero row `k` is divided by the
*     diagonal and its multiple subtracted from the rows below `k`.
*
* @private
* @param {NonNegativeInteger} fin - first solved row
* @param {integer} u - the solved row that underflowed to zero, or `-1`
* @param {NonNegativeInteger} MM - order of the folded triangle
* @param {Float64Array} A - matrix
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry
* @param {integer} ea1 - row stride of the folded triangle
* @param {integer} ea2 - column stride of the folded triangle
* @param {boolean} nounit - whether the diagonal is read
* @param {Float64Array} B - right-hand side
* @param {NonNegativeInteger} pc - index of the column's row 0
* @param {integer} eb1 - row stride of the folded column
* @param {number} sb - multiplier of `b`
*/
function finishLeft( fin, u, MM, A, oa, ea1, ea2, nounit, B, pc, eb1, sb ) {
	let pa;
	let pb;
	let x;
	let t;
	let r;
	let l;
	let k;
	for ( r = 0; r < fin; r++ ) {
		t = sb * B[ pc + ( r * eb1 ) ];
		pa = oa + ( r * ea1 ) + ( ( MM - 1 ) * ea2 );
		pb = pc + ( ( MM - 1 ) * eb1 );
		for ( l = MM - 1; l >= fin; l-- ) {
			x = B[ pb ];
			if ( x !== 0.0 || l === u ) {
				t -= A[ pa ] * x;
			}
			pa -= ea2;
			pb -= eb1;
		}
		B[ pc + ( r * eb1 ) ] = t;
	}
	for ( k = fin - 1; k >= 0; k-- ) {
		pb = pc + ( k * eb1 );
		t = B[ pb ];
		if ( t !== 0.0 ) {
			if ( nounit ) {
				t /= A[ oa + ( k * ( ea1 + ea2 ) ) ];
				B[ pb ] = t;
			}
			pa = oa + ( k * ea2 );
			pb = pc;
			for ( r = 0; r < k; r++ ) {
				B[ pb ] -= A[ pa ] * t;
				pa += ea1;
				pb += eb1;
			}
		}
	}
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
* -   Blocked substitution with a 4×4 register tile. All eight
*     (side, uplo, transa) structural combinations are folded into a single
*     upper-triangular backward-substitution kernel via effective strides:
*     `side='right'` transposes the whole problem (X*op(A) = alpha*B is
*     op(A)^T*X^T = alpha*B^T), `transa` swaps A's strides, and an effectively
*     lower-triangular system is index-reversed into an upper one by negating
*     strides and shifting offsets. Rows are solved in 4-row blocks from the
*     bottom up, four columns of B at a time.
* -   Six of the eight folded branches keep the reference's order (ticket
*     0133): each entry starts from `alpha*b` (`b` for the right side with a
*     transpose, which multiplies the solution by alpha at the end, as the
*     reference does) and subtracts one term at a time from the far end toward
*     the diagonal, then is divided by the diagonal (left) or multiplied by its
*     reciprocal (right). (left, lower, transpose) and (right, lower,
*     no-transpose) sum outward from the diagonal in the reference, which
*     admits only a one-row kernel; they keep the tile's order (the update
*     summed from zero, then subtracted), rounding only.
* -   The reference skips a zero multiplier. A tile whose result holds a zero
*     is solved again in the reference's order, with its skips (`refRows`), so
*     the signs of zero results are the reference's on every branch.
* -   The unit diagonal is never read when `diag='unit'`; only the stored
*     triangle is read; A is never written.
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
	let u12, u13, u23, d0 = NaN, d1 = NaN, d2 = NaN, d3 = NaN, a0, a1, a2, a3, b0, b1;
	let b2, b3, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, t0, t1, t2, t3, pa, pb;
	let x00, x01, x02, x03, x10, x11, x12, x13, x20, x21, x22, x23, x30, x31, x32, x33;
	let r0 = NaN, r1 = NaN, r2 = NaN, r3 = NaN, pk, pl, kl, i0, i, j, l, w, pc, sa, sx, azero, verified, uf, c;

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

	// Zero skips with non-finite data (ticket 0156): the reference skips an
	// update whose multiplier is zero (`IF (B(K,J).NE.ZERO)` on the left with
	// no transpose, with the division by the diagonal inside the skip;
	// `IF (A(K,J).NE.ZERO)` on the right). The tiled path below multiplies
	// anyway, which changes the result when the other factor is an Inf or NaN
	// (0*Inf = NaN) or a skipped division is 0/0. Such calls run the reference
	// order instead:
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
		azero = ( kl === 1 );
	} else {
		azero = ( side !== 'left' && strictMayHaveZero( MM, A, ea1, ea2, oa ) );
		if ( azero && hasNonFinite( M, N, B, strideB1, strideB2, offsetB ) ) {
			return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		}
		kl = ( nb > 0 ) ? 4 : 1;
		if ( SAVE.length < MM * kl ) {
			SAVE = new Float64Array( MM * kl );
		}
		copyBlock( true, MM, kl, B, eb1, eb2, ob, SAVE );
		verified = false;
	}

	const left = ( side === 'left' );
	const notrans = ( transa === 'no-transpose' );

	// (L,T,L) and (R,N,L) sum outward from the diagonal; they keep the tile's
	// order (ticket 0133, see the Notes above):
	const asc = ( uplo !== 'upper' && left !== notrans );

	// Right side, transpose: the reference solves with the unscaled B and
	// applies ALPHA to each solved column (IF (ALPHA.NE.ONE) B(I,K) = ALPHA*B(I,K));
	// one pass over B at the end gives the same products:
	const rtPost = ( !left && !notrans );
	const sb = ( rtPost ) ? 1.0 : alpha;
	const scaleAfter = ( rtPost && alpha !== 1.0 );

	// A term the reference skips adds a zero, so with finite data it decides
	// at most the sign of a zero result, as does the tile's order on the
	// outward branches. A result that is zero is solved again in the
	// reference's order with its skips (refRows): always on the left with no
	// transpose (zskip 1, a zero solved entry) and on the outward branches;
	// on the right (zskip 2) when A's strict triangle may hold a zero. The
	// left side with a transpose skips nothing (zskip 0).
	const zskip = ( left ) ? ( ( notrans ) ? 1 : 0 ) : 2;
	const zchk = ( asc || zskip === 1 || ( zskip === 2 && azero ) );

	for ( j = 0; j < NN; j += w ) {
		w = ( j < nb ) ? 4 : 1;
		pc = ob + ( j * eb2 );
		uf = -1;
		if ( w === 4 ) {
			for ( i0 = MM - 4; i0 >= rem; i0 -= 4 ) {
				kl = MM - i0 - 4;
				pb = pc + ( i0 * eb1 );
				if ( asc ) {
					// Accumulate the update over the solved rows below the
					// block, nearest first, from zero:
					c00 = 0.0; c10 = 0.0; c20 = 0.0; c30 = 0.0;
					c01 = 0.0; c11 = 0.0; c21 = 0.0; c31 = 0.0;
					c02 = 0.0; c12 = 0.0; c22 = 0.0; c32 = 0.0;
					c03 = 0.0; c13 = 0.0; c23 = 0.0; c33 = 0.0;
					pa0 = oa + ( i0 * ea1 ) + ( ( i0 + 4 ) * ea2 );
					pa1 = pa0 + ea1;
					pa2 = pa1 + ea1;
					pa3 = pa2 + ea1;
					pb0 = pb + ( 4 * eb1 );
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
				} else {
					// Start each entry from sb*b and subtract the solved rows'
					// terms one at a time, far end first (l = MM-1 down to i0+4):
					pb0 = pb;
					pb1 = pb0 + eb2;
					pb2 = pb1 + eb2;
					pb3 = pb2 + eb2;
					c00 = sb * B[ pb0 ]; c10 = sb * B[ pb0 + eb1 ]; c20 = sb * B[ pb0 + ( 2 * eb1 ) ]; c30 = sb * B[ pb0 + ( 3 * eb1 ) ];
					c01 = sb * B[ pb1 ]; c11 = sb * B[ pb1 + eb1 ]; c21 = sb * B[ pb1 + ( 2 * eb1 ) ]; c31 = sb * B[ pb1 + ( 3 * eb1 ) ];
					c02 = sb * B[ pb2 ]; c12 = sb * B[ pb2 + eb1 ]; c22 = sb * B[ pb2 + ( 2 * eb1 ) ]; c32 = sb * B[ pb2 + ( 3 * eb1 ) ];
					c03 = sb * B[ pb3 ]; c13 = sb * B[ pb3 + eb1 ]; c23 = sb * B[ pb3 + ( 2 * eb1 ) ]; c33 = sb * B[ pb3 + ( 3 * eb1 ) ];
					pa0 = oa + ( i0 * ea1 ) + ( ( MM - 1 ) * ea2 );
					pa1 = pa0 + ea1;
					pa2 = pa1 + ea1;
					pa3 = pa2 + ea1;
					pb0 = pc + ( ( MM - 1 ) * eb1 );
					pb1 = pb0 + eb2;
					pb2 = pb1 + eb2;
					pb3 = pb2 + eb2;
					for ( l = 0; l < kl; l++ ) {
						pk = l * ea2;
						a0 = A[ pa0 - pk ]; a1 = A[ pa1 - pk ]; a2 = A[ pa2 - pk ]; a3 = A[ pa3 - pk ];
						pl = l * eb1;
						b0 = B[ pb0 - pl ]; b1 = B[ pb1 - pl ]; b2 = B[ pb2 - pl ]; b3 = B[ pb3 - pl ];
						c00 -= a0 * b0; c10 -= a1 * b0; c20 -= a2 * b0; c30 -= a3 * b0;
						c01 -= a0 * b1; c11 -= a1 * b1; c21 -= a2 * b1; c31 -= a3 * b1;
						c02 -= a0 * b2; c12 -= a1 * b2; c22 -= a2 * b2; c32 -= a3 * b2;
						c03 -= a0 * b3; c13 -= a1 * b3; c23 -= a2 * b3; c33 -= a3 * b3;
					}
				}

				// The 4×4 upper-triangular corner, bottom row first:
				pa = oa + ( i0 * ( ea1 + ea2 ) );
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
					if ( !left ) {
						r0 = 1.0 / d0; r1 = 1.0 / d1; r2 = 1.0 / d2; r3 = 1.0 / d3;
					}
				}
				if ( asc ) {
					// The tile's order: x = alpha*b - c - (corner terms, nearest first).
					pb0 = pb;
					pb1 = pb0 + eb2;
					pb2 = pb1 + eb2;
					pb3 = pb2 + eb2;
					c30 = ( alpha * B[ pb0 + ( 3 * eb1 ) ] ) - c30; c31 = ( alpha * B[ pb1 + ( 3 * eb1 ) ] ) - c31;
					c32 = ( alpha * B[ pb2 + ( 3 * eb1 ) ] ) - c32; c33 = ( alpha * B[ pb3 + ( 3 * eb1 ) ] ) - c33;
					if ( !nounit ) {
						x30 = c30; x31 = c31; x32 = c32; x33 = c33;
					} else if ( left ) {
						x30 = c30 / d3; x31 = c31 / d3; x32 = c32 / d3; x33 = c33 / d3;
					} else {
						x30 = r3 * c30; x31 = r3 * c31; x32 = r3 * c32; x33 = r3 * c33;
					}
					c20 = ( alpha * B[ pb0 + ( 2 * eb1 ) ] ) - c20 - ( u23 * x30 ); c21 = ( alpha * B[ pb1 + ( 2 * eb1 ) ] ) - c21 - ( u23 * x31 );
					c22 = ( alpha * B[ pb2 + ( 2 * eb1 ) ] ) - c22 - ( u23 * x32 ); c23 = ( alpha * B[ pb3 + ( 2 * eb1 ) ] ) - c23 - ( u23 * x33 );
					if ( !nounit ) {
						x20 = c20; x21 = c21; x22 = c22; x23 = c23;
					} else if ( left ) {
						x20 = c20 / d2; x21 = c21 / d2; x22 = c22 / d2; x23 = c23 / d2;
					} else {
						x20 = r2 * c20; x21 = r2 * c21; x22 = r2 * c22; x23 = r2 * c23;
					}
					c10 = ( alpha * B[ pb0 + eb1 ] ) - c10 - ( u12 * x20 ) - ( u13 * x30 ); c11 = ( alpha * B[ pb1 + eb1 ] ) - c11 - ( u12 * x21 ) - ( u13 * x31 );
					c12 = ( alpha * B[ pb2 + eb1 ] ) - c12 - ( u12 * x22 ) - ( u13 * x32 ); c13 = ( alpha * B[ pb3 + eb1 ] ) - c13 - ( u12 * x23 ) - ( u13 * x33 );
					if ( !nounit ) {
						x10 = c10; x11 = c11; x12 = c12; x13 = c13;
					} else if ( left ) {
						x10 = c10 / d1; x11 = c11 / d1; x12 = c12 / d1; x13 = c13 / d1;
					} else {
						x10 = r1 * c10; x11 = r1 * c11; x12 = r1 * c12; x13 = r1 * c13;
					}
					c00 = ( alpha * B[ pb0 ] ) - c00 - ( u01 * x10 ) - ( u02 * x20 ) - ( u03 * x30 );
					c01 = ( alpha * B[ pb1 ] ) - c01 - ( u01 * x11 ) - ( u02 * x21 ) - ( u03 * x31 );
					c02 = ( alpha * B[ pb2 ] ) - c02 - ( u01 * x12 ) - ( u02 * x22 ) - ( u03 * x32 );
					c03 = ( alpha * B[ pb3 ] ) - c03 - ( u01 * x13 ) - ( u02 * x23 ) - ( u03 * x33 );
				} else {
					// The reference's order: within a row, the far column first.
					if ( !nounit ) {
						x30 = c30; x31 = c31; x32 = c32; x33 = c33;
					} else if ( left ) {
						x30 = c30 / d3; x31 = c31 / d3; x32 = c32 / d3; x33 = c33 / d3;
					} else {
						x30 = r3 * c30; x31 = r3 * c31; x32 = r3 * c32; x33 = r3 * c33;
					}
					c20 -= u23 * x30; c21 -= u23 * x31; c22 -= u23 * x32; c23 -= u23 * x33;
					if ( !nounit ) {
						x20 = c20; x21 = c21; x22 = c22; x23 = c23;
					} else if ( left ) {
						x20 = c20 / d2; x21 = c21 / d2; x22 = c22 / d2; x23 = c23 / d2;
					} else {
						x20 = r2 * c20; x21 = r2 * c21; x22 = r2 * c22; x23 = r2 * c23;
					}
					c10 -= u13 * x30; c11 -= u13 * x31; c12 -= u13 * x32; c13 -= u13 * x33;
					c10 -= u12 * x20; c11 -= u12 * x21; c12 -= u12 * x22; c13 -= u12 * x23;
					if ( !nounit ) {
						x10 = c10; x11 = c11; x12 = c12; x13 = c13;
					} else if ( left ) {
						x10 = c10 / d1; x11 = c11 / d1; x12 = c12 / d1; x13 = c13 / d1;
					} else {
						x10 = r1 * c10; x11 = r1 * c11; x12 = r1 * c12; x13 = r1 * c13;
					}
					c00 -= u03 * x30; c01 -= u03 * x31; c02 -= u03 * x32; c03 -= u03 * x33;
					c00 -= u02 * x20; c01 -= u02 * x21; c02 -= u02 * x22; c03 -= u02 * x23;
					c00 -= u01 * x10; c01 -= u01 * x11; c02 -= u01 * x12; c03 -= u01 * x13;
				}
				if ( !nounit ) {
					x00 = c00; x01 = c01; x02 = c02; x03 = c03;
				} else if ( left ) {
					x00 = c00 / d0; x01 = c01 / d0; x02 = c02 / d0; x03 = c03 / d0;
				} else {
					x00 = r0 * c00; x01 = r0 * c01; x02 = r0 * c02; x03 = r0 * c03;
				}
				if ( zchk && ( x00 === 0.0 || x10 === 0.0 || x20 === 0.0 || x30 === 0.0 || x01 === 0.0 || x11 === 0.0 || x21 === 0.0 || x31 === 0.0 || x02 === 0.0 || x12 === 0.0 || x22 === 0.0 || x32 === 0.0 || x03 === 0.0 || x13 === 0.0 || x23 === 0.0 || x33 === 0.0 ) ) { // eslint-disable-line max-len
					// A zero result: solve the four columns' rows again in the reference's order.
					for ( l = 0; l < 4; l++ ) {
						uf = refRows( i0, i0 + 4, MM, A, oa, ea1, ea2, nounit, B, pc + ( l * eb2 ), eb1, sb, asc, zskip );
						if ( uf >= 0 ) {
							// A solved entry underflowed to zero: finish the block in the reference's column order.
							for ( c = 0; c < 4; c++ ) {
								finishLeft( ( c < l ) ? i0 : ( ( c === l ) ? uf : i0 + 4 ), ( c === l ) ? uf : -1, MM, A, oa, ea1, ea2, nounit, B, pc + ( c * eb2 ), eb1, sb ); // eslint-disable-line max-len
							}
							break;
						}
					}
					if ( uf >= 0 ) {
						break;
					}
				} else {
					pb0 = pb;
					B[ pb0 ] = x00; B[ pb0 + eb1 ] = x10; B[ pb0 + ( 2 * eb1 ) ] = x20; B[ pb0 + ( 3 * eb1 ) ] = x30;
					pb0 += eb2;
					B[ pb0 ] = x01; B[ pb0 + eb1 ] = x11; B[ pb0 + ( 2 * eb1 ) ] = x21; B[ pb0 + ( 3 * eb1 ) ] = x31;
					pb0 += eb2;
					B[ pb0 ] = x02; B[ pb0 + eb1 ] = x12; B[ pb0 + ( 2 * eb1 ) ] = x22; B[ pb0 + ( 3 * eb1 ) ] = x32;
					pb0 += eb2;
					B[ pb0 ] = x03; B[ pb0 + eb1 ] = x13; B[ pb0 + ( 2 * eb1 ) ] = x23; B[ pb0 + ( 3 * eb1 ) ] = x33;
				}
			}
		}

		// The rows left (all of an odd column; the top `rem` rows of a block),
		// one at a time, `w` columns:
		for ( i = ( ( w === 4 ) ? rem : MM ) - 1; i >= 0 && uf < 0; i-- ) {
			pb = pc + ( i * eb1 );
			t0 = sb * B[ pb ];
			t1 = 0.0; // read only when w === 4
			t2 = 0.0;
			t3 = 0.0;
			if ( w === 4 ) {
				t1 = sb * B[ pb + eb2 ];
				t2 = sb * B[ pb + ( 2 * eb2 ) ];
				t3 = sb * B[ pb + ( 3 * eb2 ) ];
			}
			if ( asc ) {
				pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb0 = pc + ( ( i + 1 ) * eb1 );
				sa = ea2;
				sx = eb1;
			} else {
				pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
				pb0 = pc + ( ( MM - 1 ) * eb1 );
				sa = -ea2;
				sx = -eb1;
			}
			if ( w === 4 ) {
				for ( l = i + 1; l < MM; l++ ) {
					a0 = A[ pa ];
					pa += sa;
					t0 -= a0 * B[ pb0 ];
					t1 -= a0 * B[ pb0 + eb2 ];
					t2 -= a0 * B[ pb0 + ( 2 * eb2 ) ];
					t3 -= a0 * B[ pb0 + ( 3 * eb2 ) ];
					pb0 += sx;
				}
			} else {
				for ( l = i + 1; l < MM; l++ ) {
					t0 -= A[ pa ] * B[ pb0 ];
					pa += sa;
					pb0 += sx;
				}
			}
			if ( nounit ) {
				d0 = A[ oa + ( i * ( ea1 + ea2 ) ) ];
				if ( left ) {
					t0 /= d0;
					if ( w === 4 ) {
						t1 /= d0; t2 /= d0; t3 /= d0;
					}
				} else {
					r0 = 1.0 / d0;
					t0 = r0 * t0;
					if ( w === 4 ) {
						t1 = r0 * t1; t2 = r0 * t2; t3 = r0 * t3;
					}
				}
			}
			if ( zchk && ( t0 === 0.0 || ( w === 4 && ( t1 === 0.0 || t2 === 0.0 || t3 === 0.0 ) ) ) ) {
				for ( l = 0; l < w; l++ ) {
					uf = refRows( i, i + 1, MM, A, oa, ea1, ea2, nounit, B, pc + ( l * eb2 ), eb1, sb, asc, zskip );
					if ( uf >= 0 ) {
						for ( c = 0; c < w; c++ ) {
							finishLeft( ( c < l ) ? i : ( ( c === l ) ? uf : i + 1 ), ( c === l ) ? uf : -1, MM, A, oa, ea1, ea2, nounit, B, pc + ( c * eb2 ), eb1, sb ); // eslint-disable-line max-len
						}
						break;
					}
				}
			} else {
				B[ pb ] = t0;
				if ( w === 4 ) {
					B[ pb + eb2 ] = t1;
					B[ pb + ( 2 * eb2 ) ] = t2;
					B[ pb + ( 3 * eb2 ) ] = t3;
				}
			}
		}
		if ( !verified ) {
			verified = true;
			if ( hasNonFinite( MM, w, B, eb1, eb2, ob ) ) {
				copyBlock( false, MM, w, B, eb1, eb2, ob, SAVE );
				if ( triangleState( MM, A, ea1, ea2, oa ) === 2 ) {
					return referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
				}
				j -= w; // solve the block again, now known to take the tiled path
			}
		}
	}
	if ( scaleAfter ) {
		// Right side, transpose: B = alpha*Y once every column is solved, in
		// storage order (the reference applies ALPHA to each solved column):
		scale( M, N, alpha, B, strideB1, strideB2, offsetB );
	}
	return B;
}


// EXPORTS //

export default dtrsm;
