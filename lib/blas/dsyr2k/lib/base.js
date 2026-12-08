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

// The 16 values of a 4x4 tile of C after the beta pass (no-transpose zero results; see tiled). Module-level scratch
// reused across calls; safe because the kernel never calls out while the buffer is live:
const SAVE = new Float64Array( 16 );


// FUNCTIONS //

/**
* Adds `alpha*X(i:i+3,:)*Y(j:j+3,:)^T` to the 4×4 block of `C` at `pc` (16 register accumulators summed from zero in `l` order; dgemm pattern, see lib/blas/dgemm/lib/base.js).
*
* @private
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar multiplier
* @param {Float64Array} X - first input matrix
* @param {integer} xr - stride between rows of `X`
* @param {integer} xk - stride between columns of `X`
* @param {NonNegativeInteger} px0 - index of `X(i,0)`
* @param {Float64Array} Y - second input matrix
* @param {integer} yr - stride between rows of `Y`
* @param {integer} yk - stride between columns of `Y`
* @param {NonNegativeInteger} py0 - index of `Y(j,0)`
* @param {Float64Array} C - input/output matrix
* @param {NonNegativeInteger} pc - index of `C(i,j)`
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
*/
function tile( K, alpha, X, xr, xk, px0, Y, yr, yk, py0, C, pc, sc1, sc2 ) {
	// 16 register accumulators declared first -- V8 register allocation is
	// Sensitive to declaration order; accumulators before loop variables gives
	// A reproducible ~15% improvement (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, px1, px2, px3, py1, py2, py3, pcc, pxk, pyk, a0, a1, a2, a3;
	let b0, b1, b2, b3, l;

	c00=0.0; c10=0.0; c20=0.0; c30=0.0;
	c01=0.0; c11=0.0; c21=0.0; c31=0.0;
	c02=0.0; c12=0.0; c22=0.0; c32=0.0;
	c03=0.0; c13=0.0; c23=0.0; c33=0.0;

	px1 = px0 + xr;
	px2 = px1 + xr;
	px3 = px2 + xr;
	py1 = py0 + yr;
	py2 = py1 + yr;
	py3 = py2 + yr;

	for ( l = 0; l < K; l++ ) {
		pxk = l * xk;
		pyk = l * yk;
		a0 = X[ px0 + pxk ]; a1 = X[ px1 + pxk ]; a2 = X[ px2 + pxk ]; a3 = X[ px3 + pxk ];
		b0 = Y[ py0 + pyk ]; b1 = Y[ py1 + pyk ]; b2 = Y[ py2 + pyk ]; b3 = Y[ py3 + pyk ];
		c00+=a0*b0; c10+=a1*b0; c20+=a2*b0; c30+=a3*b0;
		c01+=a0*b1; c11+=a1*b1; c21+=a2*b1; c31+=a3*b1;
		c02+=a0*b2; c12+=a1*b2; c22+=a2*b2; c32+=a3*b2;
		c03+=a0*b3; c13+=a1*b3; c23+=a2*b3; c33+=a3*b3;
	}

	pcc = pc;
	C[pcc]+=alpha*c00; C[pcc+sc1]+=alpha*c10; C[pcc+(2*sc1)]+=alpha*c20; C[pcc+(3*sc1)]+=alpha*c30;
	pcc = pc + sc2;
	C[pcc]+=alpha*c01; C[pcc+sc1]+=alpha*c11; C[pcc+(2*sc1)]+=alpha*c21; C[pcc+(3*sc1)]+=alpha*c31;
	pcc = pc + (2*sc2);
	C[pcc]+=alpha*c02; C[pcc+sc1]+=alpha*c12; C[pcc+(2*sc1)]+=alpha*c22; C[pcc+(3*sc1)]+=alpha*c32;
	pcc = pc + (3*sc2);
	C[pcc]+=alpha*c03; C[pcc+sc1]+=alpha*c13; C[pcc+(2*sc1)]+=alpha*c23; C[pcc+(3*sc1)]+=alpha*c33;
}

/**
* Returns `C(ii,jj)` formed in the reference's no-transpose order from its value `c` after the beta pass: `c = (c + A(ii,l)*(alpha*B(jj,l))) + B(ii,l)*(alpha*A(jj,l))` for `l = 0..K-1`, skipping a pair `A(jj,l) = B(jj,l) = 0`.
*
* @private
* @param {NonNegativeInteger} ii - row index
* @param {NonNegativeInteger} jj - column index
* @param {number} c - `C(ii,jj)` after the beta pass
* @param {NonNegativeInteger} K - number of columns of `A` and `B`
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @returns {number} `C(ii,jj)`
*/
function refCell( ii, jj, c, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB ) {
	let x;
	let y;
	let l;

	for ( l = 0; l < K; l++ ) {
		x = A[ offsetA + ( jj * ar ) + ( l * ak ) ];
		y = B[ offsetB + ( jj * br ) + ( l * bk ) ];
		if ( x !== 0.0 || y !== 0.0 ) {
			c = ( c + ( A[ offsetA + ( ii * ar ) + ( l * ak ) ] * ( alpha * y ) ) ) + ( B[ offsetB + ( ii * br ) + ( l * bk ) ] * ( alpha * x ) );
		}
	}
	return c;
}

/**
* Copies the 4×4 block of `C` at `q` to `SAVE` (column by column).
*
* @private
* @param {Float64Array} C - matrix
* @param {NonNegativeInteger} q - index of the block's first element
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
*/
function save( C, q, sc1, sc2 ) {
	const q1 = q + sc2;
	const q2 = q1 + sc2;
	const q3 = q2 + sc2;
	SAVE[ 0 ] = C[ q ]; SAVE[ 1 ] = C[ q + sc1 ]; SAVE[ 2 ] = C[ q + ( 2 * sc1 ) ]; SAVE[ 3 ] = C[ q + ( 3 * sc1 ) ];
	SAVE[ 4 ] = C[ q1 ]; SAVE[ 5 ] = C[ q1 + sc1 ]; SAVE[ 6 ] = C[ q1 + ( 2 * sc1 ) ]; SAVE[ 7 ] = C[ q1 + ( 3 * sc1 ) ];
	SAVE[ 8 ] = C[ q2 ]; SAVE[ 9 ] = C[ q2 + sc1 ]; SAVE[ 10 ] = C[ q2 + ( 2 * sc1 ) ]; SAVE[ 11 ] = C[ q2 + ( 3 * sc1 ) ];
	SAVE[ 12 ] = C[ q3 ]; SAVE[ 13 ] = C[ q3 + sc1 ]; SAVE[ 14 ] = C[ q3 + ( 2 * sc1 ) ]; SAVE[ 15 ] = C[ q3 + ( 3 * sc1 ) ];
}

/**
* Tests whether the 4×4 block of `C` at `q` holds a zero (of either sign).
*
* @private
* @param {Float64Array} C - matrix
* @param {NonNegativeInteger} q - index of the block's first element
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @returns {boolean} boolean indicating whether the block holds a zero
*/
function hasZero( C, q, sc1, sc2 ) {
	const q1 = q + sc2;
	const q2 = q1 + sc2;
	const q3 = q2 + sc2;
	return (
		C[ q ] === 0.0 || C[ q + sc1 ] === 0.0 || C[ q + ( 2 * sc1 ) ] === 0.0 || C[ q + ( 3 * sc1 ) ] === 0.0 ||
		C[ q1 ] === 0.0 || C[ q1 + sc1 ] === 0.0 || C[ q1 + ( 2 * sc1 ) ] === 0.0 || C[ q1 + ( 3 * sc1 ) ] === 0.0 ||
		C[ q2 ] === 0.0 || C[ q2 + sc1 ] === 0.0 || C[ q2 + ( 2 * sc1 ) ] === 0.0 || C[ q2 + ( 3 * sc1 ) ] === 0.0 ||
		C[ q3 ] === 0.0 || C[ q3 + sc1 ] === 0.0 || C[ q3 + ( 2 * sc1 ) ] === 0.0 || C[ q3 + ( 3 * sc1 ) ] === 0.0
	);
}

/**
* Accumulates `C(triangle) += alpha*op(A)*op(B)^T + alpha*op(B)*op(A)^T` off the diagonal using 4x4 register tiles, where `op(A)` and `op(B)` are N-by-K matrices addressed through effective strides.
*
* ## Notes
*
* -   `op(A)(i,l) = A[ offsetA + (i*ar) + (l*ak) ]` and likewise for `op(B)`, so a single kernel covers both transpose
*     modes and both storage layouts.
* -   Each element gets `(C + alpha*TEMP1) + alpha*TEMP2`, `TEMP1 = op(A)(i,:)·op(B)(j,:)` and
*     `TEMP2 = op(B)(i,:)·op(A)(j,:)` summed from zero in `l` order: a full 4×4 tile adds both products in turn
*     (`tile`, twice); the diagonal-straddling fringe and the row/column remainders use scalar loops with exact
*     triangle bounds. The diagonal of `C` is left alone: `dsyr2k` accumulates it first.
* -   With `zfix` (no-transpose, whose order is not the reference's), an element whose result is zero, of either
*     sign, is formed again in the reference's order (`refCell`) from its value after the beta pass (a tile's 16 are
*     kept in `SAVE`): the order and the reference's zero skips decide the sign of a zero, so zero results match the
*     reference exactly and only the rounding of a nonzero result differs.
* -   The opposite triangle of `C` is never read or written.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - first input matrix
* @param {integer} ar - effective stride of the row dimension of `op(A)`
* @param {integer} ak - effective stride of the reduction dimension of `op(A)`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - effective stride of the row dimension of `op(B)`
* @param {integer} bk - effective stride of the reduction dimension of `op(B)`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @param {boolean} zfix - boolean indicating whether to form zero results again in the reference's order
* @returns {Float64Array} `C`
*/
function tiled( upper, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix ) {
	let i0, i1, j, i, r, c, q;

	const nb = N - ( N % 4 ); // last full 4-column block boundary
	for ( j = 0; j < nb; j += 4 ) {
		// Full 4x4 tiles: rows i..i+3 above the diagonal block (upper) or below it (lower)...
		i0 = ( upper ) ? 0 : j + 4;
		i1 = ( upper ) ? j : N - ( ( N - i0 ) % 4 );
		for ( i = i0; i < i1; i += 4 ) {
			q = offsetC + ( i * sc1 ) + ( j * sc2 );
			if ( zfix ) {
				save( C, q, sc1, sc2 );
			}
			tile( K, alpha, A, ar, ak, offsetA + ( i * ar ), B, br, bk, offsetB + ( j * br ), C, q, sc1, sc2 );
			tile( K, alpha, B, br, bk, offsetB + ( i * br ), A, ar, ak, offsetA + ( j * ar ), C, q, sc1, sc2 );
			if ( zfix && hasZero( C, q, sc1, sc2 ) ) {
				for ( c = 0; c < 4; c++ ) {
					for ( r = 0; r < 4; r++ ) {
						if ( C[ q + ( r * sc1 ) + ( c * sc2 ) ] === 0.0 ) {
							C[ q + ( r * sc1 ) + ( c * sc2 ) ] = refCell( i + r, j + c, SAVE[ ( 4 * c ) + r ], K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB );
						}
					}
				}
			}
		}

		// Diagonal-straddling fringe (and, lower, the remainder rows i1..N-1): scalar, exact bounds...
		for ( c = j; c < j + 4; c++ ) {
			if ( upper ) {
				cells( j, c, c, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix );
			} else {
				cells( c + 1, j + 4, c, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix );
				cells( i1, N, c, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix );
			}
		}
	}

	// Remainder columns nb..N-1 (scalar, exact triangle bounds)...
	for ( c = nb; c < N; c++ ) {
		cells( ( upper ) ? 0 : c + 1, ( upper ) ? c : N, c, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix );
	}
	return C;
}

/**
* Updates rows `i0..i1-1` of column `jj` of `C` element by element: `C(ii,jj) = (C(ii,jj) + alpha*TEMP1) + alpha*TEMP2`, the dot products summed from zero in `l` order (see `tiled`, also for `zfix`).
*
* @private
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - one past the last row
* @param {NonNegativeInteger} jj - column index
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - first input matrix
* @param {integer} ar - effective stride of the row dimension of `op(A)`
* @param {integer} ak - effective stride of the reduction dimension of `op(A)`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - effective stride of the row dimension of `op(B)`
* @param {integer} bk - effective stride of the reduction dimension of `op(B)`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @param {boolean} zfix - boolean indicating whether to form a zero result again in the reference's order
*/
function cells( i0, i1, jj, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, zfix ) {
	let t1, t2, c0, c, q, ii, l;

	const paj = offsetA + ( jj * ar );
	const pbj = offsetB + ( jj * br );
	for ( ii = i0; ii < i1; ii++ ) {
		t1 = 0.0;
		t2 = 0.0;
		for ( l = 0; l < K; l++ ) {
			t1 += A[ offsetA + ( ii * ar ) + ( l * ak ) ] * B[ pbj + ( l * bk ) ];
		}
		for ( l = 0; l < K; l++ ) {
			t2 += B[ offsetB + ( ii * br ) + ( l * bk ) ] * A[ paj + ( l * ak ) ];
		}
		q = offsetC + ( ii * sc1 ) + ( jj * sc2 );
		c0 = C[ q ];
		c = ( c0 + ( alpha * t1 ) ) + ( alpha * t2 );
		if ( zfix && c === 0.0 ) {
			c = refCell( ii, jj, c0, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB );
		}
		C[ q ] = c;
	}
}


/**
* Accumulates `C(triangle) += alpha*A*B^T + alpha*B*A^T` (no-transpose) in the reference order, with the reference's skip of a zero `A(j,l)` and `B(j,l)`.
*
* ## Notes
*
* -   The reference forms `TEMP1 = ALPHA*B(J,L)`, `TEMP2 = ALPHA*A(J,L)` and updates column `J` of `C` only when
*     `A(J,L)` or `B(J,L)` is nonzero, so an infinity or NaN in `A(I,L)` or `B(I,L)` (or in `alpha`) does not reach
*     `C(I,J)` through a zero pair. `dsyr2k` runs this path when `A`, `B` or `alpha` holds a value that is not finite;
*     with finite values the skip changes no value (only the sign of a zero), and the register-tiled kernel runs.
* -   Beta has already been applied to the stored triangle. With `diag` false the diagonal of `C` is left alone
*     (the caller has already accumulated it).
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A` and `B`
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - first input matrix (N-by-K)
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix (N-by-K)
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} strideC1 - stride of the first dimension of `C`
* @param {integer} strideC2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @param {boolean} diag - boolean indicating whether to update the diagonal of `C`
* @returns {Float64Array} `C`
*/
function reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, diag ) {
	let temp1;
	let temp2;
	let ajl;
	let bjl;
	let i0;
	let i1;
	let ia;
	let ib;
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
			bjl = B[ offsetB + ( j * strideB1 ) + ( l * strideB2 ) ];
			if ( ajl !== 0.0 || bjl !== 0.0 ) {
				temp1 = alpha * bjl;
				temp2 = alpha * ajl;
				ia = offsetA + ( i0 * strideA1 ) + ( l * strideA2 );
				ib = offsetB + ( i0 * strideB1 ) + ( l * strideB2 );
				ic = offsetC + ( i0 * strideC1 ) + ( j * strideC2 );
				for ( i = i0; i < i1; i++ ) {
					C[ ic ] = C[ ic ] + ( A[ ia ] * temp1 ) + ( B[ ib ] * temp2 );
					ia += strideA1;
					ib += strideB1;
					ic += strideC1;
				}
			}
		}
	}
	return C;
}


// MAIN //

/**
* Performs one of the symmetric rank 2k operations C := α·A·Bᵀ + α·B·Aᵀ + β·C, or C := α·Aᵀ·B + α·Bᵀ·A + β·C.
*
* ## Notes
*
* -   4x4 register-tiled kernel over the stored triangle (dgemm pattern; see
*     lib/blas/dgemm/lib/base.js and bench/dgemm-opt/). Beta scaling is
*     applied to the triangle first (reference order), then the two rank-k
*     products are accumulated in two sequential tiled passes over the
*     triangle: `C += alpha*op(A)*op(B)^T`, then `C += alpha*op(B)*op(A)^T`.
*     The second pass is the first with `A` and `B` swapped, so one private
*     helper covers both. Fusing the two products into a single tile pass
*     would need 32 accumulators, which spills in V8 (see bench/dgemm-opt/).
* -   Transpose is in the reference's order, so it matches reference BLAS bit
*     for bit: each pass adds `alpha*TEMP` (a dot product summed from zero)
*     to C, which is `(beta*C + alpha*TEMP1) + alpha*TEMP2`; with `beta = 0`
*     the beta pass stores `-0`, so the first pass gives exactly
*     `alpha*TEMP1`, signed zeros included. No-transpose departs: the
*     reference adds `A(i,l)*TEMP1` and `B(i,l)*TEMP2` into C for each `l`
*     in turn, and matching that costs 8-19% at large sizes (ticket 0133,
*     DIFFERENCES.md). Only the rounding of a nonzero result departs: a zero
*     result is formed again in the reference's order (`zfix`, see `tiled`).
* -   General-stride formulation: effective strides (`ar`, `ak`) and (`br`,
*     `bk`) derived from the transpose flag cover both trans modes and both
*     layouts with one kernel. C(i,j) += op(A)(i,:)·op(B)(j,:) + op(B)(i,:)·op(A)(j,:).
* -   The opposite triangle of C is never read or written; A and B are never
*     written.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} N - order of matrix C
* @param {NonNegativeInteger} K - number of columns of A and B (if trans = 'no-transpose') or rows (if trans = 'transpose')
* @param {number} alpha - scalar multiplier for A*B^T + B*A^T
* @param {Float64Array} A - first input matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - second input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output symmetric matrix (only upper or lower triangle accessed)
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
* @returns {Float64Array} `C`
*/
function dsyr2k( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let chk, pa, pb, ic, z0, t, i, j, l;

	const upper = ( uplo === 'upper' );
	const nota = ( trans === 'no-transpose' );

	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const sc1 = strideC1;
	const sc2 = strideC2;

	// Effective strides: op(A) is N-by-K and op(A)(i,l) = A[ offsetA + (i*ar) + (l*ak) ]...
	const ar = ( nota ) ? strideA1 : strideA2;
	const ak = ( nota ) ? strideA2 : strideA1;
	const br = ( nota ) ? strideB1 : strideB2;
	const bk = ( nota ) ? strideB2 : strideB1;

	if ( K === 0 && !nota && alpha !== 0.0 ) {
		// The reference's dot-form branch still forms C = alpha*0 + alpha*0 (or beta*C + alpha*0 + alpha*0): a non-finite alpha gives NaN, and the sign of a zero can change...
		t = alpha * 0.0;
		for ( j = 0; j < N; j++ ) {
			i = ( upper ) ? 0 : j;
			l = ( upper ) ? j + 1 : N;
			ic = offsetC + ( i * sc1 ) + ( j * sc2 );
			for ( ; i < l; i++ ) {
				C[ ic ] = ( beta === 0.0 ) ? t + t : ( ( beta * C[ ic ] ) + t ) + t;
				ic += sc1;
			}
		}
		return C;
	}

	// Apply beta to the stored triangle first (reference behavior). With beta = 0 the transpose branch stores alpha*TEMP1 + alpha*TEMP2; a -0 here makes the later C += alpha*TEMP1 give exactly alpha*TEMP1 (x + -0 = x for every x, the sign of a zero included)...
	z0 = ( !nota && alpha !== 0.0 ) ? -0.0 : 0.0;
	if ( beta !== 1.0 ) {
		if ( upper ) {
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

	// The reference (no-transpose) skips the update of column j when A(j,l) = B(j,l) = 0; that changes a value only when A, B or alpha is not finite (ticket 0156)...
	if ( nota && alpha - alpha !== 0.0 ) {
		return reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, sc1, sc2, offsetC, true );
	}

	// The diagonal first, as the two passes would add it: C(j,j) += alpha*t, twice, with t = op(A)(j,:)·op(B)(j,:) (op(B)(j,:)·op(A)(j,:) has the same products). t is not finite exactly when row j of op(A) or op(B) holds an infinity or NaN (or it overflows), so this also detects, at no extra cost, the inputs for which the reference's skips matter...
	chk = 0.0;
	for ( j = 0; j < N; j++ ) {
		pa = offsetA + ( j * ar );
		pb = offsetB + ( j * br );
		t = 0.0;
		for ( l = 0; l < K; l++ ) {
			t += A[ pa + ( l * ak ) ] * B[ pb + ( l * bk ) ];
		}
		ic = offsetC + ( j * sc1 ) + ( j * sc2 );
		z0 = C[ ic ];
		C[ ic ] = ( z0 + ( alpha * t ) ) + ( alpha * t );
		if ( nota && C[ ic ] === 0.0 ) {
			// A zero result: its sign is the reference order's (and skips')...
			C[ ic ] = refCell( j, j, z0, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB );
		}
		chk += t * 0.0;
	}
	if ( nota && chk !== 0.0 ) {
		// Not finite: the off-diagonal part in the reference order, with its skips...
		return reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, sc1, sc2, offsetC, false );
	}

	// C(triangle) += alpha*op(A)*op(B)^T + alpha*op(B)*op(A)^T off the diagonal, both products in turn per tile...
	tiled( upper, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, nota );
	return C;
}


// EXPORTS //

export default dsyr2k;
