/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// VARIABLES //

// Strip length along K for the no-transpose column factors:
const KB = 256;

// Column factors alpha*A(j..j+3,l) for one 4-column block and one strip of K. Module-level scratch (8 KiB) reused
// across calls; safe because the kernel never calls out while the buffer is live:
const W = new Float64Array( 4 * KB );


// FUNCTIONS //

/**
* Accumulates `C(triangle) += alpha*A*A^T` (no-transpose) in the reference order, with the reference's skip of a zero `A(j,l)`.
*
* ## Notes
*
* -   The reference forms `TEMP = ALPHA*A(J,L)` and updates column `J` of `C` only when `A(J,L)` is nonzero, so an
*     infinity or NaN in `A(I,L)` (or in `alpha`) does not reach `C(I,J)` through a zero `A(J,L)`. `dsyrk` runs this
*     path when `A` or `alpha` holds a value that is not finite; with finite values the skip changes no value (only
*     the sign of a zero), and the register-tiled kernel runs.
* -   Beta has already been applied to the stored triangle. With `diag` false the diagonal of `C` is left alone
*     (the caller has already accumulated it).
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - input matrix (N-by-K)
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} strideC1 - stride of the first dimension of `C`
* @param {integer} strideC2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @param {boolean} diag - boolean indicating whether to update the diagonal of `C`
* @returns {Float64Array} `C`
*/
function reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, C, strideC1, strideC2, offsetC, diag ) {
	let temp;
	let ajl;
	let i0;
	let i1;
	let ia;
	let ic;
	let i;
	let j;
	let l;

	const d = ( diag ) ? 0 : 1;
	for ( j = 0; j < N; j++ ) {
		i0 = ( upper ) ? 0 : j + d;
		i1 = ( upper ) ? j + 1 - d : N;
		for ( l = 0; l < K; l++ ) {
			ajl = A[ offsetA + ( j * strideA1 ) + ( l * strideA2 ) ];
			if ( ajl !== 0.0 ) {
				temp = alpha * ajl;
				ia = offsetA + ( i0 * strideA1 ) + ( l * strideA2 );
				ic = offsetC + ( i0 * strideC1 ) + ( j * strideC2 );
				for ( i = i0; i < i1; i++ ) {
					C[ ic ] += temp * A[ ia ];
					ia += strideA1;
					ic += strideC1;
				}
			}
		}
	}
	return C;
}

/**
* Fills `W` with `alpha*op(A)(j+c,l0+m)`, `c = 0..3`, `m = 0..kl-1`, the values the reference's `TEMP` takes for one 4-column block and one strip of `K`.
*
* @private
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - input matrix
* @param {integer} ar - stride between rows of `op(A)`
* @param {integer} ak - stride between columns of `op(A)`
* @param {NonNegativeInteger} p - index of `op(A)(j,l0)`
* @param {NonNegativeInteger} kl - strip length
* @returns {boolean} boolean indicating whether any of the strip's `op(A)(j+c,l)` is zero
*/
function fill( alpha, A, ar, ak, p, kl ) {
	let a0;
	let a1;
	let a2;
	let a3;
	let z;
	let r;
	let m;

	z = false;
	for ( m = 0; m < kl; m++ ) {
		r = p + ( m * ak );
		a0 = A[ r ];
		a1 = A[ r + ar ];
		a2 = A[ r + ( 2 * ar ) ];
		a3 = A[ r + ( 3 * ar ) ];
		if ( a0 === 0.0 || a1 === 0.0 || a2 === 0.0 || a3 === 0.0 ) {
			z = true;
		}
		W[ 4 * m ] = alpha * a0;
		W[ ( 4 * m ) + 1 ] = alpha * a1;
		W[ ( 4 * m ) + 2 ] = alpha * a2;
		W[ ( 4 * m ) + 3 ] = alpha * a3;
	}
	return z;
}

/**
* Updates rows `i0..i1-1` of columns `j..j+3` of `C` over one strip of `K` in the reference's column order, skipping a zero `op(A)(jj,l)` as the reference does (`W` holds the strip's `alpha*op(A)(jj,l)`).
*
* @private
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - one past the last row
* @param {NonNegativeInteger} j - first column of the block
* @param {NonNegativeInteger} l0 - first column of `op(A)` in the strip
* @param {NonNegativeInteger} kl - strip length
* @param {Float64Array} A - input matrix
* @param {integer} ar - stride between rows of `op(A)`
* @param {integer} ak - stride between columns of `op(A)`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
*/
function skipStrip( i0, i1, j, l0, kl, A, ar, ak, offsetA, C, sc1, sc2, offsetC ) {
	let temp;
	let pa;
	let pc;
	let c;
	let i;
	let m;

	for ( c = 0; c < 4; c++ ) {
		for ( m = 0; m < kl; m++ ) {
			if ( A[ offsetA + ( ( j + c ) * ar ) + ( ( l0 + m ) * ak ) ] !== 0.0 ) {
				temp = W[ ( 4 * m ) + c ];
				pa = offsetA + ( i0 * ar ) + ( ( l0 + m ) * ak );
				pc = offsetC + ( i0 * sc1 ) + ( ( j + c ) * sc2 );
				for ( i = i0; i < i1; i++ ) {
					C[ pc ] += temp * A[ pa ];
					pa += ar;
					pc += sc1;
				}
			}
		}
	}
}

/**
* Updates one element `C(ii,jj)` in the reference's order: `C(ii,jj) += (alpha*op(A)(jj,l))*op(A)(ii,l)` for `l = 0..K-1`, skipping a zero `op(A)(jj,l)`.
*
* ## Notes
*
* -   With finite values the skip changes only the sign of a zero (`-0 + +0` is `+0`), so the loop tests for a zero only
*     when `op(A)` holds one (`skip`).
*
* @private
* @param {NonNegativeInteger} ii - row index
* @param {NonNegativeInteger} jj - column index
* @param {NonNegativeInteger} K - number of columns of `op(A)`
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - input matrix
* @param {integer} ar - stride between rows of `op(A)`
* @param {integer} ak - stride between columns of `op(A)`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} C - input/output matrix
* @param {NonNegativeInteger} q - index of `C(ii,jj)`
* @param {boolean} skip - boolean indicating whether `op(A)` may hold a zero
*/
function cell( ii, jj, K, alpha, A, ar, ak, offsetA, C, q, skip ) {
	let ajl;
	let c;
	let l;

	const pi = offsetA + ( ii * ar );
	const pj = offsetA + ( jj * ar );
	c = C[ q ];
		for ( l = 0; l < K; l++ ) {
			ajl = A[ pj + ( l * ak ) ];
			if ( ajl !== 0.0 ) {
				c += ( alpha * ajl ) * A[ pi + ( l * ak ) ];
			}
		}
	C[ q ] = c;
}
function cellF( ii, jj, K, alpha, A, ar, ak, offsetA, C, q ) {
	let c;
	let l;
	const pi = offsetA + ( ii * ar );
	const pj = offsetA + ( jj * ar );
	c = C[ q ];
		for ( l = 0; l < K; l++ ) {
			c += ( alpha * A[ pj + ( l * ak ) ] ) * A[ pi + ( l * ak ) ];
		}
	C[ q ] = c;
}

/**
* Accumulates `C(triangle) += alpha*A*A^T` (no-transpose, finite `alpha`) in the reference's per-element order with 4×4 register tiles.
*
* ## Notes
*
* -   Beta has already been applied. The reference updates column `J` of `C` as `C(I,J) = C(I,J) + TEMP*A(I,L)` with
*     `TEMP = ALPHA*A(J,L)`, for `L = 1..K` in turn, skipping a zero `A(J,L)`. Each tile keeps that order: its
*     accumulators start from `C`, and the column factors `alpha*A(j..j+3,l)` come from `W`, filled once per 4-column
*     block and strip of `K` (a strip boundary stores and reloads the accumulators, which changes no bits). A block
*     whose strip holds a zero `A(j+c,l)` runs that strip in the reference's column order with the skip instead; the
*     diagonal-straddling fringe and the remainders use scalar loops with the skip.
* -   The diagonal comes first; it also notes whether `A` holds a zero (`hz`). A non-finite result flags a row of `A` that is not finite (or an overflow), and then
*     the off-diagonal part runs in `reference()`, whose skips keep an infinity or NaN out of `C` the way the
*     reference does (ticket 0156).
*
* @private
* @param {boolean} up - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - scalar multiplier (finite)
* @param {Float64Array} A - input matrix (N-by-K)
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @returns {Float64Array} `C`
*/
function diagonal( N, K, alpha, A, ar, ak, offsetA, C, sc1, sc2, offsetC ) {
	let chk = 0.0;
	let hz = 0;
	let jj, pa, p, tt, l, a0;
	for ( jj = 0; jj < N; jj++ ) {
		pa = offsetA + ( jj * ar );
		p = offsetC + ( jj * sc1 ) + ( jj * sc2 );
		tt = C[ p ];
		for ( l = 0; l < K; l++ ) {
			a0 = A[ pa + ( l * ak ) ];
			if ( a0 === 0.0 ) {
				hz = 1;
			} else {
				tt += ( alpha * a0 ) * a0;
			}
		}
		C[ p ] = tt;
		chk += tt * 0.0;
	}
	return ( chk !== 0.0 ) ? 2 : hz;
}
function axpy( up, N, K, alpha, A, ar, ak, offsetA, C, sc1, sc2, offsetC ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, pa0, pa1, pa2, pa3, pcc, pak, a0, a1, a2, a3, b0, b1, b2;
	let b3, pc, pw, jj, ii, pa, tt, chk, hz, kl, l0, i0, i1, i, j, l, p;

	// The diagonal first, in the reference order...
	chk = diagonal( N, K, alpha, A, ar, ak, offsetA, C, sc1, sc2, offsetC );
	hz = ( chk === 1 );
	if ( chk === 2 ) {
		// Not finite: the off-diagonal part in the reference order, with its skips...
		return reference( up, N, K, alpha, A, ar, ak, offsetA, C, sc1, sc2, offsetC, false );
	}

	const nb = N - ( N % 4 ); // last full 4-column block boundary
	for ( j = 0; j < nb; j += 4 ) {
		// Rows of the full 4×4 tiles in columns j..j+3: above the diagonal block (upper), or below it (lower)...
		if ( up ) {
			i0 = 0;
			i1 = j;
		} else {
			i0 = j + 4;
			i1 = N - ( ( N - i0 ) % 4 );
		}
		if ( i1 > i0 ) {
			for ( l0 = 0; l0 < K; l0 += KB ) {
				kl = ( K - l0 < KB ) ? K - l0 : KB;
				if ( fill( alpha, A, ar, ak, offsetA + ( j * ar ) + ( l0 * ak ), kl ) ) {
					skipStrip( i0, i1, j, l0, kl, A, ar, ak, offsetA, C, sc1, sc2, offsetC );
					continue;
				}
				for ( i = i0; i < i1; i += 4 ) {
					pc = offsetC + ( i * sc1 ) + ( j * sc2 );
					pcc = pc;
					c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
					pcc = pc + sc2;
					c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
					pcc = pc + (2*sc2);
					c02=C[pcc]; c12=C[pcc+sc1]; c22=C[pcc+(2*sc1)]; c32=C[pcc+(3*sc1)];
					pcc = pc + (3*sc2);
					c03=C[pcc]; c13=C[pcc+sc1]; c23=C[pcc+(2*sc1)]; c33=C[pcc+(3*sc1)];

					pa0 = offsetA + ( i * ar ) + ( l0 * ak );
					pa1 = pa0 + ar;
					pa2 = pa1 + ar;
					pa3 = pa2 + ar;

					for ( l = 0; l < kl; l++ ) {
						pak = l * ak;
						a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
						pw = l * 4; b0 = W[ pw ]; b1 = W[ pw + 1 ]; b2 = W[ pw + 2 ]; b3 = W[ pw + 3 ];
						c00+=b0*a0; c10+=b0*a1; c20+=b0*a2; c30+=b0*a3;
						c01+=b1*a0; c11+=b1*a1; c21+=b1*a2; c31+=b1*a3;
						c02+=b2*a0; c12+=b2*a1; c22+=b2*a2; c32+=b2*a3;
						c03+=b3*a0; c13+=b3*a1; c23+=b3*a2; c33+=b3*a3;
					}

					pcc = pc;
					C[pcc]=c00; C[pcc+sc1]=c10; C[pcc+(2*sc1)]=c20; C[pcc+(3*sc1)]=c30;
					pcc = pc + sc2;
					C[pcc]=c01; C[pcc+sc1]=c11; C[pcc+(2*sc1)]=c21; C[pcc+(3*sc1)]=c31;
					pcc = pc + (2*sc2);
					C[pcc]=c02; C[pcc+sc1]=c12; C[pcc+(2*sc1)]=c22; C[pcc+(3*sc1)]=c32;
					pcc = pc + (3*sc2);
					C[pcc]=c03; C[pcc+sc1]=c13; C[pcc+(2*sc1)]=c23; C[pcc+(3*sc1)]=c33;
				}
			}
		}

		// Diagonal-straddling fringe (and, lower, the remainder rows i1..N-1): scalar, exact bounds...
		for ( jj = j; jj < j + 4; jj++ ) {
			if ( up ) {
				for ( ii = j; ii < jj; ii++ ) {
					if ( hz ) { cell( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); } else { cellF( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); }
				}
			} else {
				for ( ii = jj + 1; ii < j + 4; ii++ ) {
					if ( hz ) { cell( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); } else { cellF( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); }
				}
				for ( ii = i1; ii < N; ii++ ) {
					if ( hz ) { cell( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); } else { cellF( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); }
				}
			}
		}
	}

	// Remainder columns nb..N-1 (scalar, exact triangle bounds)...
	for ( jj = nb; jj < N; jj++ ) {
		i0 = ( up ) ? 0 : jj + 1;
		i1 = ( up ) ? jj : N;
		for ( ii = i0; ii < i1; ii++ ) {
			if ( hz ) { cell( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); } else { cellF( ii, jj, K, alpha, A, ar, ak, offsetA, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ) ); }
		}
	}
	return C;
}


// MAIN //

/**
* Performs one of the symmetric rank k operations C := α·A·Aᵀ + β·C, or C := α·Aᵀ·A + β·C.
*
* ## Notes
*
* -   4×4 register-tiled kernel over the stored triangle (dgemm pattern; see
*     lib/blas/dgemm/lib/base.js and bench/dgemm-opt/). Beta scaling is
*     applied to the triangle first (reference order), then alpha*op(A)*op(A)^T
*     is accumulated: full 4×4 tiles that lie entirely within the triangle use
*     the register-tiled K-loop; the diagonal-straddling fringe and row/column
*     remainders use scalar loops with exact triangle bounds.
* -   Every element is formed in the reference's order, so results match
*     reference BLAS bit for bit: no-transpose adds `(alpha*A(j,l))*A(i,l)`
*     into C in turn (`axpy`), transpose forms `alpha*TEMP` from a dot product
*     summed from zero (the tiles below).
* -   General-stride formulation: effective strides (ar, ak) derived from the
*     transpose flag cover both trans modes and both layouts with one kernel.
*     Row i and row j of op(A) are addressed through the same effective
*     strides, exactly like dgemm's op(A)/op(B).
* -   The opposite triangle of C is never read or written.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} N - order of matrix C
* @param {NonNegativeInteger} K - number of columns of A (if trans = 'no-transpose') or rows (if trans = 'transpose')
* @param {number} alpha - scalar multiplier for A*A^T or A^T*A
* @param {Float64Array} A - input matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output symmetric matrix (only upper or lower triangle accessed)
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
* @returns {Float64Array} `C`
*/
function dsyrk( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC ) {
	// 16 register accumulators declared first — V8 register allocation is
	// Sensitive to declaration order; accumulators before loop variables gives
	// A reproducible ~15% improvement (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, pcc, pak, a0, a1, a2;
	let a3, b0, b1, b2, b3, pc, ic, jj, ii, pa, pb, tt, z0, i, j, l;

	const up = ( uplo === 'upper' );
	const nt = ( trans === 'no-transpose' );

	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const sc1 = strideC1;
	const sc2 = strideC2;

	// Effective strides: op(A) is N×K and op(A)(i,l) = A[ offsetA + (i*ar) + (l*ak) ]
	const ar = ( nt ) ? strideA1 : strideA2;
	const ak = ( nt ) ? strideA2 : strideA1;

	if ( K === 0 && !nt && alpha !== 0.0 ) {
		// The reference's dot-form branch still forms C = alpha*0 (+ beta*C): a non-finite alpha gives NaN, and the sign of a zero can change...
		for ( j = 0; j < N; j++ ) {
			i = ( up ) ? 0 : j;
			l = ( up ) ? j + 1 : N;
			ic = offsetC + ( i * sc1 ) + ( j * sc2 );
			for ( ; i < l; i++ ) {
				C[ ic ] = ( beta === 0.0 ) ? alpha * 0.0 : ( alpha * 0.0 ) + ( beta * C[ ic ] );
				ic += sc1;
			}
		}
		return C;
	}

	// Apply beta to the stored triangle first (reference behavior). With beta = 0 the transpose branch stores alpha*TEMP; a -0 here makes the later C += alpha*TEMP give exactly that (x + -0 = x for every x, the sign of a zero included)...
	z0 = ( !nt && alpha !== 0.0 ) ? -0.0 : 0.0;
	if ( beta !== 1.0 ) {
		if ( up ) {
			if ( beta === 0.0 ) {
				for ( j = 0; j < N; j++ ) {
					ic = offsetC + ( j * sc2 );
					for ( i = 0; i <= j; i++ ) {
						C[ ic ] = z0;
						ic += sc1;
					}
				}
			} else {
				for ( j = 0; j < N; j++ ) {
					ic = offsetC + ( j * sc2 );
					for ( i = 0; i <= j; i++ ) {
						C[ ic ] *= beta;
						ic += sc1;
					}
				}
			}
		} else if ( beta === 0.0 ) {
			for ( j = 0; j < N; j++ ) {
				ic = offsetC + ( j * sc1 ) + ( j * sc2 );
				for ( i = j; i < N; i++ ) {
					C[ ic ] = z0;
					ic += sc1;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				ic = offsetC + ( j * sc1 ) + ( j * sc2 );
				for ( i = j; i < N; i++ ) {
					C[ ic ] *= beta;
					ic += sc1;
				}
			}
		}
	}
	if ( alpha === 0.0 || K === 0 ) {
		return C;
	}

	if ( nt ) {
		// The reference skips the update of column j when A(j,l) = 0, so a non-finite alpha does not reach C through a zero A(j,l) (ticket 0156)...
		if ( alpha - alpha !== 0.0 ) {
			return reference( up, N, K, alpha, A, strideA1, strideA2, offsetA, C, sc1, sc2, offsetC, true );
		}
		return axpy( up, N, K, alpha, A, ar, ak, offsetA, C, sc1, sc2, offsetC );
	}

	// Transpose: each C(i,j) gets alpha*TEMP, TEMP = op(A)(i,:)·op(A)(j,:) summed from zero in l order, as in the reference. The diagonal first...
	for ( jj = 0; jj < N; jj++ ) {
		pa = offsetA + ( jj * ar );
		a0 = 0.0;
		for ( l = 0; l < K; l++ ) {
			a0 += A[ pa + ( l * ak ) ] * A[ pa + ( l * ak ) ];
		}
		C[ offsetC + ( jj * sc1 ) + ( jj * sc2 ) ] += alpha * a0;
	}

	// Accumulate C(triangle) += alpha * op(A)^T * op(A) with 4×4 register tiles...
	const nb = N - ( N % 4 ); // last full 4-column block boundary
	if ( up ) {
		for ( j = 0; j < nb; j += 4 ) {
			pb0 = offsetA + ( j * ar );
			pb1 = pb0 + ar;
			pb2 = pb1 + ar;
			pb3 = pb2 + ar;

			// Full 4×4 tiles strictly within the upper triangle: rows i..i+3 with i+3 <= j
			for ( i = 0; i + 3 <= j; i += 4 ) {
				c00=0.0; c10=0.0; c20=0.0; c30=0.0;
				c01=0.0; c11=0.0; c21=0.0; c31=0.0;
				c02=0.0; c12=0.0; c22=0.0; c32=0.0;
				c03=0.0; c13=0.0; c23=0.0; c33=0.0;

				pa0 = offsetA + ( i * ar );
				pa1 = pa0 + ar;
				pa2 = pa1 + ar;
				pa3 = pa2 + ar;

				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
					b0 = A[ pb0 + pak ]; b1 = A[ pb1 + pak ]; b2 = A[ pb2 + pak ]; b3 = A[ pb3 + pak ];
					c00+=a0*b0; c10+=a1*b0; c20+=a2*b0; c30+=a3*b0;
					c01+=a0*b1; c11+=a1*b1; c21+=a2*b1; c31+=a3*b1;
					c02+=a0*b2; c12+=a1*b2; c22+=a2*b2; c32+=a3*b2;
					c03+=a0*b3; c13+=a1*b3; c23+=a2*b3; c33+=a3*b3;
				}

				pc = offsetC + ( i * sc1 ) + ( j * sc2 );
				pcc = pc;
				C[pcc]+=alpha*c00; C[pcc+sc1]+=alpha*c10; C[pcc+(2*sc1)]+=alpha*c20; C[pcc+(3*sc1)]+=alpha*c30;
				pcc = pc + sc2;
				C[pcc]+=alpha*c01; C[pcc+sc1]+=alpha*c11; C[pcc+(2*sc1)]+=alpha*c21; C[pcc+(3*sc1)]+=alpha*c31;
				pcc = pc + (2*sc2);
				C[pcc]+=alpha*c02; C[pcc+sc1]+=alpha*c12; C[pcc+(2*sc1)]+=alpha*c22; C[pcc+(3*sc1)]+=alpha*c32;
				pcc = pc + (3*sc2);
				C[pcc]+=alpha*c03; C[pcc+sc1]+=alpha*c13; C[pcc+(2*sc1)]+=alpha*c23; C[pcc+(3*sc1)]+=alpha*c33;
			}

			// Diagonal-straddling fringe: rows i..jj for each column jj (scalar, exact bounds)
			for ( jj = j; jj < j + 4; jj++ ) {
				pb = offsetA + ( jj * ar );
				for ( ii = i; ii < jj; ii++ ) {
					tt = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
				}
			}
		}

		// Remainder columns nb..N-1 (scalar, exact triangle bounds)
		for ( jj = nb; jj < N; jj++ ) {
			pb = offsetA + ( jj * ar );
			for ( ii = 0; ii < jj; ii++ ) {
				tt = 0.0;
				pa = offsetA + ( ii * ar );
				for ( l = 0; l < K; l++ ) {
					tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
			}
		}
	} else {
		for ( j = 0; j < nb; j += 4 ) {
			pb0 = offsetA + ( j * ar );
			pb1 = pb0 + ar;
			pb2 = pb1 + ar;
			pb3 = pb2 + ar;

			// Diagonal-straddling fringe: rows jj..j+3 for each column jj (scalar, exact bounds)
			for ( jj = j; jj < j + 4; jj++ ) {
				pb = offsetA + ( jj * ar );
				for ( ii = jj + 1; ii < j + 4; ii++ ) {
					tt = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
				}
			}

			// Full 4×4 tiles strictly below the diagonal block: rows i..i+3 with i >= j+4
			for ( i = j + 4; i + 4 <= N; i += 4 ) {
				c00=0.0; c10=0.0; c20=0.0; c30=0.0;
				c01=0.0; c11=0.0; c21=0.0; c31=0.0;
				c02=0.0; c12=0.0; c22=0.0; c32=0.0;
				c03=0.0; c13=0.0; c23=0.0; c33=0.0;

				pa0 = offsetA + ( i * ar );
				pa1 = pa0 + ar;
				pa2 = pa1 + ar;
				pa3 = pa2 + ar;

				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
					b0 = A[ pb0 + pak ]; b1 = A[ pb1 + pak ]; b2 = A[ pb2 + pak ]; b3 = A[ pb3 + pak ];
					c00+=a0*b0; c10+=a1*b0; c20+=a2*b0; c30+=a3*b0;
					c01+=a0*b1; c11+=a1*b1; c21+=a2*b1; c31+=a3*b1;
					c02+=a0*b2; c12+=a1*b2; c22+=a2*b2; c32+=a3*b2;
					c03+=a0*b3; c13+=a1*b3; c23+=a2*b3; c33+=a3*b3;
				}

				pc = offsetC + ( i * sc1 ) + ( j * sc2 );
				pcc = pc;
				C[pcc]+=alpha*c00; C[pcc+sc1]+=alpha*c10; C[pcc+(2*sc1)]+=alpha*c20; C[pcc+(3*sc1)]+=alpha*c30;
				pcc = pc + sc2;
				C[pcc]+=alpha*c01; C[pcc+sc1]+=alpha*c11; C[pcc+(2*sc1)]+=alpha*c21; C[pcc+(3*sc1)]+=alpha*c31;
				pcc = pc + (2*sc2);
				C[pcc]+=alpha*c02; C[pcc+sc1]+=alpha*c12; C[pcc+(2*sc1)]+=alpha*c22; C[pcc+(3*sc1)]+=alpha*c32;
				pcc = pc + (3*sc2);
				C[pcc]+=alpha*c03; C[pcc+sc1]+=alpha*c13; C[pcc+(2*sc1)]+=alpha*c23; C[pcc+(3*sc1)]+=alpha*c33;
			}

			// Remainder rows i..N-1 (scalar; all four columns are stored here)
			for ( jj = j; jj < j + 4; jj++ ) {
				pb = offsetA + ( jj * ar );
				for ( ii = i; ii < N; ii++ ) {
					tt = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
				}
			}
		}

		// Remainder columns nb..N-1 (scalar, exact triangle bounds)
		for ( jj = nb; jj < N; jj++ ) {
			pb = offsetA + ( jj * ar );
			for ( ii = jj + 1; ii < N; ii++ ) {
				tt = 0.0;
				pa = offsetA + ( ii * ar );
				for ( l = 0; l < K; l++ ) {
					tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
			}
		}
	}
	return C;
}


// EXPORTS //

export default dsyrk;
