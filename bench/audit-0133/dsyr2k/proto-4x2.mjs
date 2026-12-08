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

// FUNCTIONS //

/**
* Accumulates `C(triangle) += alpha * X * Y^T` using 4x4 register tiles, where `X` and `Y` are N-by-K matrices addressed through effective strides.
*
* ## Notes
*
* -   `X(i,l) = X[ offsetX + (i*strideX1) + (l*strideX2) ]` and likewise for `Y`,
*     so a single kernel covers both transpose modes and both storage layouts.
* -   Full 4x4 tiles lying entirely within the stored triangle use the
*     16-accumulator K-loop (dgemm pattern; see lib/blas/dgemm/lib/base.js);
*     the diagonal-straddling fringe and the row/column remainders use
*     reference-style scalar loops with exact triangle bounds.
* -   The diagonal of `C` is left alone: `dsyr2k` accumulates it first (with the same formula), see there.
* -   The opposite triangle of `C` is never read or written.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar multiplier
* @param {Float64Array} X - first input matrix (N-by-K in effective strides)
* @param {integer} strideX1 - effective stride of the row dimension of `X`
* @param {integer} strideX2 - effective stride of the reduction dimension of `X`
* @param {NonNegativeInteger} offsetX - index offset for `X`
* @param {Float64Array} Y - second input matrix (N-by-K in effective strides)
* @param {integer} strideY1 - effective stride of the row dimension of `Y`
* @param {integer} strideY2 - effective stride of the reduction dimension of `Y`
* @param {NonNegativeInteger} offsetY - index offset for `Y`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} strideC1 - stride of the first dimension of `C`
* @param {integer} strideC2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @returns {Float64Array} `C`
*/
function tiled( upper, N, K, alpha, X, strideX1, strideX2, offsetX, Y, strideY1, strideY2, offsetY, C, strideC1, strideC2, offsetC, ovw ) {
	// 16 register accumulators declared first -- V8 register allocation is
	// Sensitive to declaration order; accumulators before loop variables gives
	// A reproducible ~15% improvement (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, px0, px1, px2, px3, py0, py1, py2, py3, pcc, pxk, pyk, a0, a1;
	let a2, a3, b0, b1, b2, b3, pc, jj, ii, px, py, tt, i, j, l;

	const xr = strideX1;
	const xk = strideX2;
	const yr = strideY1;
	const yk = strideY2;
	const sc1 = strideC1;
	const sc2 = strideC2;

	const nb = N - ( N % 4 ); // last full 4-column block boundary
	if ( upper ) {
		for ( j = 0; j < nb; j += 4 ) {
			py0 = offsetY + ( j * yr );
			py1 = py0 + yr;
			py2 = py1 + yr;
			py3 = py2 + yr;

			// Full 4x4 tiles strictly within the upper triangle: rows i..i+3 with i+3 <= j
			for ( i = 0; i + 3 <= j; i += 4 ) {
				c00=0.0; c10=0.0; c20=0.0; c30=0.0;
				c01=0.0; c11=0.0; c21=0.0; c31=0.0;
				c02=0.0; c12=0.0; c22=0.0; c32=0.0;
				c03=0.0; c13=0.0; c23=0.0; c33=0.0;

				px0 = offsetX + ( i * xr );
				px1 = px0 + xr;
				px2 = px1 + xr;
				px3 = px2 + xr;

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

				pc = offsetC + ( i * sc1 ) + ( j * sc2 );
				pcc = pc;
				C[ pcc ] = ( ovw ) ? alpha * c00 : C[ pcc ] + ( alpha * c00 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c10 : C[ pcc+sc1 ] + ( alpha * c10 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c20 : C[ pcc+(2*sc1) ] + ( alpha * c20 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c30 : C[ pcc+(3*sc1) ] + ( alpha * c30 );
				pcc = pc + sc2;
				C[ pcc ] = ( ovw ) ? alpha * c01 : C[ pcc ] + ( alpha * c01 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c11 : C[ pcc+sc1 ] + ( alpha * c11 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c21 : C[ pcc+(2*sc1) ] + ( alpha * c21 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c31 : C[ pcc+(3*sc1) ] + ( alpha * c31 );
				pcc = pc + (2*sc2);
				C[ pcc ] = ( ovw ) ? alpha * c02 : C[ pcc ] + ( alpha * c02 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c12 : C[ pcc+sc1 ] + ( alpha * c12 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c22 : C[ pcc+(2*sc1) ] + ( alpha * c22 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c32 : C[ pcc+(3*sc1) ] + ( alpha * c32 );
				pcc = pc + (3*sc2);
				C[ pcc ] = ( ovw ) ? alpha * c03 : C[ pcc ] + ( alpha * c03 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c13 : C[ pcc+sc1 ] + ( alpha * c13 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c23 : C[ pcc+(2*sc1) ] + ( alpha * c23 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c33 : C[ pcc+(3*sc1) ] + ( alpha * c33 );
			}

			// Diagonal-straddling fringe: rows i..jj for each column jj (scalar, exact bounds)
			for ( jj = j; jj < j + 4; jj++ ) {
				py = offsetY + ( jj * yr );
				for ( ii = i; ii < jj; ii++ ) {
					tt = 0.0;
					px = offsetX + ( ii * xr );
					for ( l = 0; l < K; l++ ) {
						tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
				}
			}
		}

		// Remainder columns nb..N-1 (scalar, exact triangle bounds)
		for ( jj = nb; jj < N; jj++ ) {
			py = offsetY + ( jj * yr );
			for ( ii = 0; ii < jj; ii++ ) {
				tt = 0.0;
				px = offsetX + ( ii * xr );
				for ( l = 0; l < K; l++ ) {
					tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
			}
		}
		return C;
	}
	for ( j = 0; j < nb; j += 4 ) {
		py0 = offsetY + ( j * yr );
		py1 = py0 + yr;
		py2 = py1 + yr;
		py3 = py2 + yr;

		// Diagonal-straddling fringe: rows jj..j+3 for each column jj (scalar, exact bounds)
		for ( jj = j; jj < j + 4; jj++ ) {
			py = offsetY + ( jj * yr );
			for ( ii = jj + 1; ii < j + 4; ii++ ) {
				tt = 0.0;
				px = offsetX + ( ii * xr );
				for ( l = 0; l < K; l++ ) {
					tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
			}
		}

		// Full 4x4 tiles strictly below the diagonal block: rows i..i+3 with i >= j+4
		for ( i = j + 4; i + 4 <= N; i += 4 ) {
			c00=0.0; c10=0.0; c20=0.0; c30=0.0;
			c01=0.0; c11=0.0; c21=0.0; c31=0.0;
			c02=0.0; c12=0.0; c22=0.0; c32=0.0;
			c03=0.0; c13=0.0; c23=0.0; c33=0.0;

			px0 = offsetX + ( i * xr );
			px1 = px0 + xr;
			px2 = px1 + xr;
			px3 = px2 + xr;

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

			pc = offsetC + ( i * sc1 ) + ( j * sc2 );
			pcc = pc;
			C[ pcc ] = ( ovw ) ? alpha * c00 : C[ pcc ] + ( alpha * c00 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c10 : C[ pcc+sc1 ] + ( alpha * c10 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c20 : C[ pcc+(2*sc1) ] + ( alpha * c20 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c30 : C[ pcc+(3*sc1) ] + ( alpha * c30 );
			pcc = pc + sc2;
			C[ pcc ] = ( ovw ) ? alpha * c01 : C[ pcc ] + ( alpha * c01 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c11 : C[ pcc+sc1 ] + ( alpha * c11 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c21 : C[ pcc+(2*sc1) ] + ( alpha * c21 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c31 : C[ pcc+(3*sc1) ] + ( alpha * c31 );
			pcc = pc + (2*sc2);
			C[ pcc ] = ( ovw ) ? alpha * c02 : C[ pcc ] + ( alpha * c02 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c12 : C[ pcc+sc1 ] + ( alpha * c12 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c22 : C[ pcc+(2*sc1) ] + ( alpha * c22 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c32 : C[ pcc+(3*sc1) ] + ( alpha * c32 );
			pcc = pc + (3*sc2);
			C[ pcc ] = ( ovw ) ? alpha * c03 : C[ pcc ] + ( alpha * c03 ); C[ pcc+sc1 ] = ( ovw ) ? alpha * c13 : C[ pcc+sc1 ] + ( alpha * c13 ); C[ pcc+(2*sc1) ] = ( ovw ) ? alpha * c23 : C[ pcc+(2*sc1) ] + ( alpha * c23 ); C[ pcc+(3*sc1) ] = ( ovw ) ? alpha * c33 : C[ pcc+(3*sc1) ] + ( alpha * c33 );
		}

		// Remainder rows i..N-1 (scalar; all four columns are stored here)
		for ( jj = j; jj < j + 4; jj++ ) {
			py = offsetY + ( jj * yr );
			for ( ii = i; ii < N; ii++ ) {
				tt = 0.0;
				px = offsetX + ( ii * xr );
				for ( l = 0; l < K; l++ ) {
					tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
			}
		}
	}

	// Remainder columns nb..N-1 (scalar, exact triangle bounds)
	for ( jj = nb; jj < N; jj++ ) {
		py = offsetY + ( jj * yr );
		for ( ii = jj + 1; ii < N; ii++ ) {
			tt = 0.0;
			px = offsetX + ( ii * xr );
			for ( l = 0; l < K; l++ ) {
				tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
			}
			C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
		}
	}
	return C;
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


function fill2( W, j0, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB ) {
	for ( let m = 0; m < K; m++ ) {
		for ( let c = 0; c < 4; c++ ) {
			W[ ( 8 * m ) + ( 2 * c ) ] = alpha * B[ offsetB + ( ( j0 + c ) * sb1 ) + ( m * sb2 ) ];
			W[ ( 8 * m ) + ( 2 * c ) + 1 ] = alpha * A[ offsetA + ( ( j0 + c ) * sa1 ) + ( m * sa2 ) ];
		}
	}
}

function cellW( W, ii, cc, jj, K, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC ) {
	const q = offsetC + ( ii * sc1 ) + ( jj * sc2 );
	let c = C[ q ];
	let pa = offsetA + ( ii * sa1 );
	let pb = offsetB + ( ii * sb1 );
	let pw = 2 * cc;
	for ( let m = 0; m < K; m++ ) {
		c = ( c + ( A[ pa ] * W[ pw ] ) ) + ( B[ pb ] * W[ pw + 1 ] );
		pa += sa2;
		pb += sb2;
		pw += 8;
	}
	C[ q ] = c;
}

function cell2( ii, jj, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC ) {
	const q = offsetC + ( ii * sc1 ) + ( jj * sc2 );
	let c = C[ q ];
	for ( let m = 0; m < K; m++ ) {
		c = ( c + ( A[ offsetA + ( ii * sa1 ) + ( m * sa2 ) ] * ( alpha * B[ offsetB + ( jj * sb1 ) + ( m * sb2 ) ] ) ) ) + ( B[ offsetB + ( ii * sb1 ) + ( m * sb2 ) ] * ( alpha * A[ offsetA + ( jj * sa1 ) + ( m * sa2 ) ] ) );
	}
	C[ q ] = c;
}

/**
* PROTO (ticket 0133): C(triangle) += alpha*A*B^T + alpha*B*A^T for trans = 'no-transpose' in the reference's per-element order:
* C(i,j) = ( C(i,j) + A(i,l)*(alpha*B(j,l)) ) + B(i,l)*(alpha*A(j,l)), l = 0..K-1, beta already applied. 4x4 tile, accumulators start from C.
*/
function axpy2( upper, N, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, a0, a1, a2, a3, b0, b1, b2, b3, t1, t2, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3;
	let qa0, qa1, qa2, qa3, qb0, qb1, qb2, qb3, pak, pbk, pc, pcc, jj, ii, tt, chk, i, j, l, p, x, y, pw;

	if ( alpha - alpha !== 0.0 ) {
		return reference( upper, N, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC, true );
	}
	chk = 0.0;
	for ( jj = 0; jj < N; jj++ ) {
		p = offsetC + ( jj * sc1 ) + ( jj * sc2 );
		tt = C[ p ];
		for ( l = 0; l < K; l++ ) {
			x = A[ offsetA + ( jj * sa1 ) + ( l * sa2 ) ];
			y = B[ offsetB + ( jj * sb1 ) + ( l * sb2 ) ];
			tt = ( tt + ( x * ( alpha * y ) ) ) + ( y * ( alpha * x ) );
		}
		C[ p ] = tt;
		chk += tt * 0.0;
	}
	if ( chk !== 0.0 ) {
		return reference( upper, N, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC, false );
	}
	const W = new Float64Array( 8 * K ); // alpha*B(j+c,l), alpha*A(j+c,l): the reference's TEMP1, TEMP2 for the current column block
	const nb = N - ( N % 4 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 4 ) {
			qa0 = offsetA + ( j * sa1 ); qa1 = qa0 + sa1; qa2 = qa1 + sa1; qa3 = qa2 + sa1;
			qb0 = offsetB + ( j * sb1 ); qb1 = qb0 + sb1; qb2 = qb1 + sb1; qb3 = qb2 + sb1; fill2( W, j, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB );
			for ( i = 0; i + 4 <= j; i += 4 ) {
				pc = offsetC + ( i * sc1 ) + ( j * sc2 );
				pa0 = offsetA + ( i * sa1 ); pa1 = pa0 + sa1; pa2 = pa1 + sa1; pa3 = pa2 + sa1;
				pb0 = offsetB + ( i * sb1 ); pb1 = pb0 + sb1; pb2 = pb1 + sb1; pb3 = pb2 + sb1;
				pcc = pc;
				c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
				pcc = pc + sc2;
				c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
				pak = 0; pbk = 0; pw = 0;
				for ( l = 0; l < K; l++ ) {
					a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
					b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
					t1 = W[ pw + 0 ]; t2 = W[ pw + 1 ];
					c00 = ( c00 + ( a0 * t1 ) ) + ( b0 * t2 ); c10 = ( c10 + ( a1 * t1 ) ) + ( b1 * t2 ); c20 = ( c20 + ( a2 * t1 ) ) + ( b2 * t2 ); c30 = ( c30 + ( a3 * t1 ) ) + ( b3 * t2 );
					t1 = W[ pw + 2 ]; t2 = W[ pw + 3 ];
					c01 = ( c01 + ( a0 * t1 ) ) + ( b0 * t2 ); c11 = ( c11 + ( a1 * t1 ) ) + ( b1 * t2 ); c21 = ( c21 + ( a2 * t1 ) ) + ( b2 * t2 ); c31 = ( c31 + ( a3 * t1 ) ) + ( b3 * t2 );
					pak += sa2; pbk += sb2; pw += 8;
				}
				pcc = pc;
				C[pcc]=c00; C[pcc+sc1]=c10; C[pcc+(2*sc1)]=c20; C[pcc+(3*sc1)]=c30;
				pcc = pc + sc2;
				C[pcc]=c01; C[pcc+sc1]=c11; C[pcc+(2*sc1)]=c21; C[pcc+(3*sc1)]=c31;
				pcc = pc + (2*sc2);
				c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
				pcc = pc + (3*sc2);
				c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
				pak = 0; pbk = 0; pw = 0;
				for ( l = 0; l < K; l++ ) {
					a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
					b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
					t1 = W[ pw + 4 ]; t2 = W[ pw + 5 ];
					c00 = ( c00 + ( a0 * t1 ) ) + ( b0 * t2 ); c10 = ( c10 + ( a1 * t1 ) ) + ( b1 * t2 ); c20 = ( c20 + ( a2 * t1 ) ) + ( b2 * t2 ); c30 = ( c30 + ( a3 * t1 ) ) + ( b3 * t2 );
					t1 = W[ pw + 6 ]; t2 = W[ pw + 7 ];
					c01 = ( c01 + ( a0 * t1 ) ) + ( b0 * t2 ); c11 = ( c11 + ( a1 * t1 ) ) + ( b1 * t2 ); c21 = ( c21 + ( a2 * t1 ) ) + ( b2 * t2 ); c31 = ( c31 + ( a3 * t1 ) ) + ( b3 * t2 );
					pak += sa2; pbk += sb2; pw += 8;
				}
				pcc = pc + (2*sc2);
				C[pcc]=c00; C[pcc+sc1]=c10; C[pcc+(2*sc1)]=c20; C[pcc+(3*sc1)]=c30;
				pcc = pc + (3*sc2);
				C[pcc]=c01; C[pcc+sc1]=c11; C[pcc+(2*sc1)]=c21; C[pcc+(3*sc1)]=c31;
			}
			for ( jj = j; jj < j + 4; jj++ ) {
				for ( ii = i; ii < jj; ii++ ) {
					cellW( W, ii, jj - j, jj, K, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC );
				}
			}
		}
		for ( jj = nb; jj < N; jj++ ) {
			for ( ii = 0; ii < jj; ii++ ) {
				cell2( ii, jj, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC );
			}
		}
		return C;
	}
	for ( j = 0; j < nb; j += 4 ) {
		qa0 = offsetA + ( j * sa1 ); qa1 = qa0 + sa1; qa2 = qa1 + sa1; qa3 = qa2 + sa1;
		qb0 = offsetB + ( j * sb1 ); qb1 = qb0 + sb1; qb2 = qb1 + sb1; qb3 = qb2 + sb1; fill2( W, j, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB );
		for ( jj = j; jj < j + 4; jj++ ) {
			for ( ii = jj + 1; ii < j + 4; ii++ ) {
				cellW( W, ii, jj - j, jj, K, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC );
			}
		}
		for ( i = j + 4; i + 4 <= N; i += 4 ) {
			pc = offsetC + ( i * sc1 ) + ( j * sc2 );
			pa0 = offsetA + ( i * sa1 ); pa1 = pa0 + sa1; pa2 = pa1 + sa1; pa3 = pa2 + sa1;
			pb0 = offsetB + ( i * sb1 ); pb1 = pb0 + sb1; pb2 = pb1 + sb1; pb3 = pb2 + sb1;
			pcc = pc;
			c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
			pcc = pc + sc2;
			c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
			pak = 0; pbk = 0; pw = 0;
			for ( l = 0; l < K; l++ ) {
				a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
				b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
				t1 = W[ pw + 0 ]; t2 = W[ pw + 1 ];
				c00 = ( c00 + ( a0 * t1 ) ) + ( b0 * t2 ); c10 = ( c10 + ( a1 * t1 ) ) + ( b1 * t2 ); c20 = ( c20 + ( a2 * t1 ) ) + ( b2 * t2 ); c30 = ( c30 + ( a3 * t1 ) ) + ( b3 * t2 );
				t1 = W[ pw + 2 ]; t2 = W[ pw + 3 ];
				c01 = ( c01 + ( a0 * t1 ) ) + ( b0 * t2 ); c11 = ( c11 + ( a1 * t1 ) ) + ( b1 * t2 ); c21 = ( c21 + ( a2 * t1 ) ) + ( b2 * t2 ); c31 = ( c31 + ( a3 * t1 ) ) + ( b3 * t2 );
				pak += sa2; pbk += sb2; pw += 8;
			}
			pcc = pc;
			C[pcc]=c00; C[pcc+sc1]=c10; C[pcc+(2*sc1)]=c20; C[pcc+(3*sc1)]=c30;
			pcc = pc + sc2;
			C[pcc]=c01; C[pcc+sc1]=c11; C[pcc+(2*sc1)]=c21; C[pcc+(3*sc1)]=c31;
			pcc = pc + (2*sc2);
			c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
			pcc = pc + (3*sc2);
			c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
			pak = 0; pbk = 0; pw = 0;
			for ( l = 0; l < K; l++ ) {
				a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
				b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
				t1 = W[ pw + 4 ]; t2 = W[ pw + 5 ];
				c00 = ( c00 + ( a0 * t1 ) ) + ( b0 * t2 ); c10 = ( c10 + ( a1 * t1 ) ) + ( b1 * t2 ); c20 = ( c20 + ( a2 * t1 ) ) + ( b2 * t2 ); c30 = ( c30 + ( a3 * t1 ) ) + ( b3 * t2 );
				t1 = W[ pw + 6 ]; t2 = W[ pw + 7 ];
				c01 = ( c01 + ( a0 * t1 ) ) + ( b0 * t2 ); c11 = ( c11 + ( a1 * t1 ) ) + ( b1 * t2 ); c21 = ( c21 + ( a2 * t1 ) ) + ( b2 * t2 ); c31 = ( c31 + ( a3 * t1 ) ) + ( b3 * t2 );
				pak += sa2; pbk += sb2; pw += 8;
			}
			pcc = pc + (2*sc2);
			C[pcc]=c00; C[pcc+sc1]=c10; C[pcc+(2*sc1)]=c20; C[pcc+(3*sc1)]=c30;
			pcc = pc + (3*sc2);
			C[pcc]=c01; C[pcc+sc1]=c11; C[pcc+(2*sc1)]=c21; C[pcc+(3*sc1)]=c31;
		}
		for ( jj = j; jj < j + 4; jj++ ) {
			for ( ii = i; ii < N; ii++ ) {
				cellW( W, ii, jj - j, jj, K, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC );
			}
		}
	}
	for ( jj = nb; jj < N; jj++ ) {
		for ( ii = jj + 1; ii < N; ii++ ) {
			cell2( ii, jj, K, alpha, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB, C, sc1, sc2, offsetC );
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
	let chk, pa, pb, ic, t, i, j, l;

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

	// Apply beta to the stored triangle first (reference behavior)...
	if ( beta !== 1.0 && !( !nota && beta === 0.0 && alpha !== 0.0 ) ) {
		if ( upper ) {
			if ( beta === 0.0 ) {
				for ( j = 0; j < N; j++ ) {
					ic = offsetC + ( j * sc2 );
					for ( i = 0; i <= j; i++ ) {
						C[ ic ] = 0.0;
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
					C[ ic ] = 0.0;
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
	// Transpose with K = 0 still forms C = alpha*0 + alpha*0 (+ beta*C), as the reference does...
	if ( alpha === 0.0 || ( nota && K === 0 ) ) {
		return C;
	}
	const ovw = ( !nota && beta === 0.0 );

	// PROTO (ticket 0133): no-transpose in the reference's per-element order...
	if ( nota ) {
		return axpy2( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, sc1, sc2, offsetC );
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
		C[ ic ] = ( ovw ) ? alpha * t : C[ ic ] + ( alpha * t );
		C[ ic ] += alpha * t;
		chk += t * 0.0;
	}
	if ( nota && chk !== 0.0 ) {
		// Not finite: the off-diagonal part in the reference order, with its skips...
		return reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, sc1, sc2, offsetC, false );
	}

	// C(triangle) += alpha*op(A)*op(B)^T, then C(triangle) += alpha*op(B)*op(A)^T (off the diagonal)...
	tiled( upper, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, ovw );
	tiled( upper, N, K, alpha, B, br, bk, offsetB, A, ar, ak, offsetA, C, sc1, sc2, offsetC, false );
	return C;
}


// EXPORTS //

export default dsyr2k;
