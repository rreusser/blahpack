/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines, max-lines-per-function, max-params, max-statements, max-depth */

// VARIABLES //

// Cache-blocking parameters (matching lib/blas/dgemm):
const MC = 128;
const NC = 64;
const KC = 256;

// Below this order of the symmetric operand (or this many columns of C on the left, rows on the right), the reference loops run:
const SMALL = 4;

// Up to this order of A (side = 'left'), each element is computed in one pass with alpha*B formed in the tile:
const SMALLM = 128;

// alpha*B for one NC x KC panel (side = 'left'), or alpha*A for one 4-column tile of one K-panel (side = 'right'), interleaved by l (fixed size, not workspace):
const PB = new Float64Array( NC * KC );

// Rows i..i+3 of A over one K-panel, interleaved by l (side = 'left'; fixed size, not workspace):
const PA = new Float64Array( 4 * KC );

// alpha*A(j+x,j+x) for the four columns of one tile (side = 'right'):
const PD = new Float64Array( 4 );


// FUNCTIONS //

/**
* Computes columns `j0..j1-1` of `C := alpha*A*B + beta*C` with the reference loops (side = 'left').
*
* @private
* @param {boolean} upper - whether the upper triangle of A is stored
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} j0 - first column
* @param {NonNegativeInteger} j1 - end column (exclusive)
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
*/
function refLeft( upper, M, j0, j1, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let temp1, temp2, pa, pb, pc, ia, ib, ic, i, j, k;
	for ( j = j0; j < j1; j++ ) {
		pb = offsetB + ( j * strideB2 ); // column j of B
		pc = offsetC + ( j * strideC2 ); // column j of C
		if ( upper ) {
			for ( i = 0; i < M; i++ ) {
				pa = offsetA + ( i * strideA2 ); // column i of A
				temp1 = alpha * B[ pb + ( i * strideB1 ) ];
				temp2 = 0.0;
				ia = pa;
				ib = pb;
				ic = pc;
				for ( k = 0; k < i; k++ ) {
					C[ ic ] += temp1 * A[ ia ];
					temp2 += B[ ib ] * A[ ia ];
					ia += strideA1;
					ib += strideB1;
					ic += strideC1;
				}
				// ia, ic now point at row i:
				if ( beta === 0.0 ) {
					C[ ic ] = ( temp1 * A[ ia ] ) + ( alpha * temp2 );
				} else {
					C[ ic ] = ( beta * C[ ic ] ) + ( temp1 * A[ ia ] ) + ( alpha * temp2 );
				}
			}
		} else {
			for ( i = M - 1; i >= 0; i-- ) {
				ia = offsetA + ( i * strideA2 ) + ( i * strideA1 ); // A(i,i)
				ib = pb + ( i * strideB1 );
				ic = pc + ( i * strideC1 );
				temp1 = alpha * B[ ib ];
				temp2 = 0.0;
				pa = ia;
				for ( k = i + 1; k < M; k++ ) {
					ia += strideA1;
					ib += strideB1;
					ic += strideC1;
					C[ ic ] += temp1 * A[ ia ];
					temp2 += B[ ib ] * A[ ia ];
				}
				ic = pc + ( i * strideC1 );
				if ( beta === 0.0 ) {
					C[ ic ] = ( temp1 * A[ pa ] ) + ( alpha * temp2 );
				} else {
					C[ ic ] = ( beta * C[ ic ] ) + ( temp1 * A[ pa ] ) + ( alpha * temp2 );
				}
			}
		}
	}
}

/**
* Computes rows `i0..i1-1`, columns `j0..j1-1` of `C := alpha*B*A + beta*C` with the reference loops (side = 'right').
*
* @private
* @param {boolean} upper - whether the upper triangle of A is stored
* @param {NonNegativeInteger} N - number of columns of C
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - end row (exclusive)
* @param {NonNegativeInteger} j0 - first column
* @param {NonNegativeInteger} j1 - end column (exclusive)
* @param {number} alpha - scalar multiplier for B*A
* @param {Float64Array} A - symmetric matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
*/
function refRight( upper, N, i0, i1, j0, j1, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let temp1, pc, pb, ic, ib, i, j, k;
	for ( j = j0; j < j1; j++ ) {
		pc = offsetC + ( j * strideC2 ) + ( i0 * strideC1 ); // C(i0,j)
		pb = offsetB + ( i0 * strideB1 ); // B(i0,0)
		temp1 = alpha * A[ offsetA + ( j * strideA1 ) + ( j * strideA2 ) ];
		ic = pc;
		ib = pb + ( j * strideB2 );
		if ( beta === 0.0 ) {
			for ( i = i0; i < i1; i++ ) {
				C[ ic ] = temp1 * B[ ib ];
				ic += strideC1;
				ib += strideB1;
			}
		} else {
			for ( i = i0; i < i1; i++ ) {
				C[ ic ] = ( beta * C[ ic ] ) + ( temp1 * B[ ib ] );
				ic += strideC1;
				ib += strideB1;
			}
		}
		for ( k = 0; k < N; k++ ) {
			if ( k === j ) {
				continue;
			}
			if ( upper === ( k < j ) ) {
				temp1 = alpha * A[ offsetA + ( k * strideA1 ) + ( j * strideA2 ) ];
			} else {
				temp1 = alpha * A[ offsetA + ( j * strideA1 ) + ( k * strideA2 ) ];
			}
			ic = pc;
			ib = pb + ( k * strideB2 );
			for ( i = i0; i < i1; i++ ) {
				C[ ic ] += temp1 * B[ ib ];
				ic += strideC1;
				ib += strideB1;
			}
		}
	}
}

/**
* Computes the single element `C(i,j)` of `C := alpha*A*B + beta*C` (side = 'left') in the reference's order: the dot part, the combine with `beta*C`, then the axpy part.
*
* @private
* @param {boolean} upper - whether the upper triangle of A is stored
* @param {NonNegativeInteger} M - number of rows of C
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
*/
function elemLeft( upper, M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j ) {
	let temp2, c, ia, ib, k;
	const pb = offsetB + ( j * strideB2 ); // column j of B
	const pd = offsetA + ( i * strideA1 ) + ( i * strideA2 ); // A(i,i)
	const pc = offsetC + ( i * strideC1 ) + ( j * strideC2 );

	// Dot part, down column i of A:
	temp2 = 0.0;
	if ( upper ) {
		ia = offsetA + ( i * strideA2 );
		ib = pb;
		for ( k = 0; k < i; k++ ) {
			temp2 += B[ ib ] * A[ ia ];
			ia += strideA1;
			ib += strideB1;
		}
	} else {
		ia = pd + strideA1;
		ib = pb + ( ( i + 1 ) * strideB1 );
		for ( k = i + 1; k < M; k++ ) {
			temp2 += B[ ib ] * A[ ia ];
			ia += strideA1;
			ib += strideB1;
		}
	}
	const d = ( alpha * B[ pb + ( i * strideB1 ) ] ) * A[ pd ];
	if ( beta === 0.0 ) {
		c = d + ( alpha * temp2 );
	} else {
		c = ( ( beta * C[ pc ] ) + d ) + ( alpha * temp2 );
	}

	// Axpy part, along row i of A:
	if ( upper ) {
		ia = pd + strideA2;
		ib = pb + ( ( i + 1 ) * strideB1 );
		for ( k = i + 1; k < M; k++ ) {
			c += ( alpha * B[ ib ] ) * A[ ia ];
			ia += strideA2;
			ib += strideB1;
		}
	} else {
		ia = pd - strideA2;
		ib = pb + ( ( i - 1 ) * strideB1 );
		for ( k = i - 1; k >= 0; k-- ) {
			c += ( alpha * B[ ib ] ) * A[ ia ];
			ia -= strideA2;
			ib -= strideB1;
		}
	}
	C[ pc ] = c;
}

/**
* Computes row `i` of `C := alpha*A*B + beta*C` (side = 'left') in columns `j0..j1-1`, four columns at a time, in the reference's order (as `elemLeft`).
*
* @private
* @param {boolean} upper - whether the upper triangle of A is stored
* @param {NonNegativeInteger} M - number of rows of C
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j0 - first column
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
*/
function leftRow( upper, M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	let c0, c1, c2, c3, a, b0, b1, b2, b3, pb0, pb1, pb2, pb3, q0, q1, q2, q3, ia, ib, j, l;
	const pd = oa + ( i * sar ) + ( i * sac ); // A(i,i)
	const d = A[ pd ];
	for ( j = j0; j < j1; j += 4 ) {
		pb0 = ob + ( j * sbc );
		pb1 = pb0 + sbc;
		pb2 = pb1 + sbc;
		pb3 = pb2 + sbc;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;

		// Dot part, down column i of A:
		c0 = 0.0; c1 = 0.0; c2 = 0.0; c3 = 0.0;
		if ( upper ) {
			for ( l = 0, ia = oa + ( i * sac ), ib = 0; l < i; l++, ia += sar, ib += sbr ) {
				a = A[ ia ];
				c0 += B[ pb0 + ib ] * a; c1 += B[ pb1 + ib ] * a; c2 += B[ pb2 + ib ] * a; c3 += B[ pb3 + ib ] * a;
			}
		} else {
			for ( l = i + 1, ia = pd + sar, ib = l * sbr; l < M; l++, ia += sar, ib += sbr ) {
				a = A[ ia ];
				c0 += B[ pb0 + ib ] * a; c1 += B[ pb1 + ib ] * a; c2 += B[ pb2 + ib ] * a; c3 += B[ pb3 + ib ] * a;
			}
		}

		// Combine:
		ib = i * sbr;
		b0 = alpha * B[ pb0 + ib ]; b1 = alpha * B[ pb1 + ib ]; b2 = alpha * B[ pb2 + ib ]; b3 = alpha * B[ pb3 + ib ];
		if ( beta === 0.0 ) {
			c0 = ( b0 * d ) + ( alpha * c0 ); c1 = ( b1 * d ) + ( alpha * c1 ); c2 = ( b2 * d ) + ( alpha * c2 ); c3 = ( b3 * d ) + ( alpha * c3 );
		} else {
			c0 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c0 );
			c1 = ( ( beta * C[ q1 ] ) + ( b1 * d ) ) + ( alpha * c1 );
			c2 = ( ( beta * C[ q2 ] ) + ( b2 * d ) ) + ( alpha * c2 );
			c3 = ( ( beta * C[ q3 ] ) + ( b3 * d ) ) + ( alpha * c3 );
		}

		// Axpy part, along row i of A:
		if ( upper ) {
			for ( l = i + 1, ia = pd + sac, ib = l * sbr; l < M; l++, ia += sac, ib += sbr ) {
				a = A[ ia ];
				c0 += ( alpha * B[ pb0 + ib ] ) * a; c1 += ( alpha * B[ pb1 + ib ] ) * a; c2 += ( alpha * B[ pb2 + ib ] ) * a; c3 += ( alpha * B[ pb3 + ib ] ) * a;
			}
		} else {
			for ( l = i - 1, ia = pd - sac, ib = l * sbr; l >= 0; l--, ia -= sac, ib -= sbr ) {
				a = A[ ia ];
				c0 += ( alpha * B[ pb0 + ib ] ) * a; c1 += ( alpha * B[ pb1 + ib ] ) * a; c2 += ( alpha * B[ pb2 + ib ] ) * a; c3 += ( alpha * B[ pb3 + ib ] ) * a;
			}
		}
		C[ q0 ] = c0; C[ q1 ] = c1; C[ q2 ] = c2; C[ q3 ] = c3;
	}
}

// The tile functions below are generated by bench/dsymm-opt/gen-base.mjs.

/**
* Computes rows `i..i+3` of C for the column tiles `j0..j1-1` (4x4 tiles) (side = 'left', upper triangle) up to the end of the diagonal block: the dot part of each element (raw `B`), the combine with `beta*C`, and the axpy terms inside the 4x4 diagonal block.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..` ascending. Only `l <= i+3` here; the rest of the axpy part (`l >= i+4`) is `leftTailUpper`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
*/
function leftHeadUpper( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, pb0, pb1, pb2, pb3, q0, q1, q2, q3;
	let j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	for ( j = j0; j < j1; j += 4 ) {
		pb0 = ob + ( j * sbc );
		pb1 = pb0 + sbc;
		pb2 = pb1 + sbc;
		pb3 = pb2 + sbc;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0;
		c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0;
		c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0;
		c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		// Dot part, l < i:
		for ( l = 0, pak = l * sar, pbk = l * sbr; l < i; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		// Diagonal block, l' = 0..3: dot terms (rows below l'), combine (row l'), axpy terms (rows above l'):
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a1 = A[ pa1 + ka0 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa2 + ka0 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa3 + ka0 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
			c01 = ( b1 * d ) + ( alpha * c01 );
			c02 = ( b2 * d ) + ( alpha * c02 );
			c03 = ( b3 * d ) + ( alpha * c03 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
			c01 = ( ( beta * C[ q1 ] ) + ( b1 * d ) ) + ( alpha * c01 );
			c02 = ( ( beta * C[ q2 ] ) + ( b2 * d ) ) + ( alpha * c02 );
			c03 = ( ( beta * C[ q3 ] ) + ( b3 * d ) ) + ( alpha * c03 );
		}
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a2 = A[ pa2 + ka1 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa3 + ka1 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
			c11 = ( b1 * d ) + ( alpha * c11 );
			c12 = ( b2 * d ) + ( alpha * c12 );
			c13 = ( b3 * d ) + ( alpha * c13 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
			c11 = ( ( beta * C[ q1 + rs1 ] ) + ( b1 * d ) ) + ( alpha * c11 );
			c12 = ( ( beta * C[ q2 + rs1 ] ) + ( b2 * d ) ) + ( alpha * c12 );
			c13 = ( ( beta * C[ q3 + rs1 ] ) + ( b3 * d ) ) + ( alpha * c13 );
		}
		a0 = A[ pa1 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a3 = A[ pa3 + ka2 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
			c21 = ( b1 * d ) + ( alpha * c21 );
			c22 = ( b2 * d ) + ( alpha * c22 );
			c23 = ( b3 * d ) + ( alpha * c23 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
			c21 = ( ( beta * C[ q1 + rs2 ] ) + ( b1 * d ) ) + ( alpha * c21 );
			c22 = ( ( beta * C[ q2 + rs2 ] ) + ( b2 * d ) ) + ( alpha * c22 );
			c23 = ( ( beta * C[ q3 + rs2 ] ) + ( b3 * d ) ) + ( alpha * c23 );
		}
		a0 = A[ pa2 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa2 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
			c31 = ( b1 * d ) + ( alpha * c31 );
			c32 = ( b2 * d ) + ( alpha * c32 );
			c33 = ( b3 * d ) + ( alpha * c33 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
			c31 = ( ( beta * C[ q1 + rs3 ] ) + ( b1 * d ) ) + ( alpha * c31 );
			c32 = ( ( beta * C[ q2 + rs3 ] ) + ( b2 * d ) ) + ( alpha * c32 );
			c33 = ( ( beta * C[ q3 + rs3 ] ) + ( b3 * d ) ) + ( alpha * c33 );
		}
		a0 = A[ pa3 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa3 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa3 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Computes rows `i..i+3` of C for the column tiles `j0..j1-1` (4x4 tiles) (side = 'left', lower triangle) up to the end of the diagonal block: the dot part of each element (raw `B`), the combine with `beta*C`, and the axpy terms inside the 4x4 diagonal block.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`. Only `l >= i` here; the rest of the axpy part (`l < i`, descending) is `leftTailLower`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
*/
function leftHeadLower( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, pb0, pb1, pb2, pb3, q0, q1, q2, q3;
	let j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	for ( j = j0; j < j1; j += 4 ) {
		pb0 = ob + ( j * sbc );
		pb1 = pb0 + sbc;
		pb2 = pb1 + sbc;
		pb3 = pb2 + sbc;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0;
		c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0;
		c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0;
		c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		// Diagonal block, dot terms (rows above l'), l' = 1..3 ascending:
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka1 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka2 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa1 + ka2 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka3 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa1 + ka3 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa2 + ka3 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		// Dot part, l >= i+4:
		for ( l = i + 4, pak = l * sar, pbk = l * sbr; l < M; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		// Diagonal block, l' = 3..0: combine (row l'), axpy terms (rows below l'):
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
			c31 = ( b1 * d ) + ( alpha * c31 );
			c32 = ( b2 * d ) + ( alpha * c32 );
			c33 = ( b3 * d ) + ( alpha * c33 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
			c31 = ( ( beta * C[ q1 + rs3 ] ) + ( b1 * d ) ) + ( alpha * c31 );
			c32 = ( ( beta * C[ q2 + rs3 ] ) + ( b2 * d ) ) + ( alpha * c32 );
			c33 = ( ( beta * C[ q3 + rs3 ] ) + ( b3 * d ) ) + ( alpha * c33 );
		}
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
			c21 = ( b1 * d ) + ( alpha * c21 );
			c22 = ( b2 * d ) + ( alpha * c22 );
			c23 = ( b3 * d ) + ( alpha * c23 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
			c21 = ( ( beta * C[ q1 + rs2 ] ) + ( b1 * d ) ) + ( alpha * c21 );
			c22 = ( ( beta * C[ q2 + rs2 ] ) + ( b2 * d ) ) + ( alpha * c22 );
			c23 = ( ( beta * C[ q3 + rs2 ] ) + ( b3 * d ) ) + ( alpha * c23 );
		}
		a3 = A[ pa2 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
			c11 = ( b1 * d ) + ( alpha * c11 );
			c12 = ( b2 * d ) + ( alpha * c12 );
			c13 = ( b3 * d ) + ( alpha * c13 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
			c11 = ( ( beta * C[ q1 + rs1 ] ) + ( b1 * d ) ) + ( alpha * c11 );
			c12 = ( ( beta * C[ q2 + rs1 ] ) + ( b2 * d ) ) + ( alpha * c12 );
			c13 = ( ( beta * C[ q3 + rs1 ] ) + ( b3 * d ) ) + ( alpha * c13 );
		}
		a2 = A[ pa1 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa1 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
			c01 = ( b1 * d ) + ( alpha * c01 );
			c02 = ( b2 * d ) + ( alpha * c02 );
			c03 = ( b3 * d ) + ( alpha * c03 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
			c01 = ( ( beta * C[ q1 ] ) + ( b1 * d ) ) + ( alpha * c01 );
			c02 = ( ( beta * C[ q2 ] ) + ( b2 * d ) ) + ( alpha * c02 );
			c03 = ( ( beta * C[ q3 ] ) + ( b3 * d ) ) + ( alpha * c03 );
		}
		a1 = A[ pa0 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa0 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa0 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Computes rows `i..i+3` of C for column `j0` (a 4x1 tile) (side = 'left', upper triangle) up to the end of the diagonal block: the dot part of each element (raw `B`), the combine with `beta*C`, and the axpy terms inside the 4x4 diagonal block.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..` ascending. Only `l <= i+3` here; the rest of the axpy part (`l >= i+4`) is `leftTailUpper`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
*/
function leftHeadUpperCol( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, pb0, q0, j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	for ( j = j0; j < j1; j += 1 ) {
		pb0 = ob + ( j * sbc );
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = 0.0;
		c10 = 0.0;
		c20 = 0.0;
		c30 = 0.0;
		// Dot part, l < i:
		for ( l = 0, pak = l * sar, pbk = l * sbr; l < i; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		// Diagonal block, l' = 0..3: dot terms (rows below l'), combine (row l'), axpy terms (rows above l'):
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a1 = A[ pa1 + ka0 ]; c10 += b0 * a1;
		a2 = A[ pa2 + ka0 ]; c20 += b0 * a2;
		a3 = A[ pa3 + ka0 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
		}
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a2 = A[ pa2 + ka1 ]; c20 += b0 * a2;
		a3 = A[ pa3 + ka1 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
		}
		a0 = A[ pa1 + ka0 ]; c00 += b0 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a3 = A[ pa3 + ka2 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
		}
		a0 = A[ pa2 + ka0 ]; c00 += b0 * a0;
		a1 = A[ pa2 + ka1 ]; c10 += b0 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
		}
		a0 = A[ pa3 + ka0 ]; c00 += b0 * a0;
		a1 = A[ pa3 + ka1 ]; c10 += b0 * a1;
		a2 = A[ pa3 + ka2 ]; c20 += b0 * a2;
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Computes rows `i..i+3` of C for column `j0` (a 4x1 tile) (side = 'left', lower triangle) up to the end of the diagonal block: the dot part of each element (raw `B`), the combine with `beta*C`, and the axpy terms inside the 4x4 diagonal block.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`. Only `l >= i` here; the rest of the axpy part (`l < i`, descending) is `leftTailLower`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
*/
function leftHeadLowerCol( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, pb0, q0, j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	for ( j = j0; j < j1; j += 1 ) {
		pb0 = ob + ( j * sbc );
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = 0.0;
		c10 = 0.0;
		c20 = 0.0;
		c30 = 0.0;
		// Diagonal block, dot terms (rows above l'), l' = 1..3 ascending:
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka1 ]; c00 += b0 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka2 ]; c00 += b0 * a0;
		a1 = A[ pa1 + ka2 ]; c10 += b0 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka3 ]; c00 += b0 * a0;
		a1 = A[ pa1 + ka3 ]; c10 += b0 * a1;
		a2 = A[ pa2 + ka3 ]; c20 += b0 * a2;
		// Dot part, l >= i+4:
		for ( l = i + 4, pak = l * sar, pbk = l * sbr; l < M; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		// Diagonal block, l' = 3..0: combine (row l'), axpy terms (rows below l'):
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
		}
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
		}
		a3 = A[ pa2 + ka3 ]; c30 += b0 * a3;
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
		}
		a2 = A[ pa1 + ka2 ]; c20 += b0 * a2;
		a3 = A[ pa1 + ka3 ]; c30 += b0 * a3;
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
		}
		a1 = A[ pa0 + ka1 ]; c10 += b0 * a1;
		a2 = A[ pa0 + ka2 ]; c20 += b0 * a2;
		a3 = A[ pa0 + ka3 ]; c30 += b0 * a3;
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Computes rows `i..i+3` of C for the column tiles `j0..j1-1` (4x4 tiles) (side = 'left', upper triangle), each element whole: the dot part (raw `B`), the combine with `beta*C`, and the axpy part, with `alpha*B` formed in the tile.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..` ascending.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
*/
function leftFullUpper( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, pb0, pb1, pb2, pb3, q0, q1, q2, q3;
	let j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	// Rows i..i+3 of A:
	const pr0 = oa + ka0;
	const pr1 = oa + ka1;
	const pr2 = oa + ka2;
	const pr3 = oa + ka3;

	for ( j = j0; j < j1; j += 4 ) {
		pb0 = ob + ( j * sbc );
		pb1 = pb0 + sbc;
		pb2 = pb1 + sbc;
		pb3 = pb2 + sbc;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0;
		c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0;
		c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0;
		c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		// Dot part, l < i:
		for ( l = 0, pak = l * sar, pbk = l * sbr; l < i; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		// Diagonal block, l' = 0..3: dot terms (rows below l'), combine (row l'), axpy terms (rows above l'):
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a1 = A[ pa1 + ka0 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa2 + ka0 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa3 + ka0 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
			c01 = ( b1 * d ) + ( alpha * c01 );
			c02 = ( b2 * d ) + ( alpha * c02 );
			c03 = ( b3 * d ) + ( alpha * c03 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
			c01 = ( ( beta * C[ q1 ] ) + ( b1 * d ) ) + ( alpha * c01 );
			c02 = ( ( beta * C[ q2 ] ) + ( b2 * d ) ) + ( alpha * c02 );
			c03 = ( ( beta * C[ q3 ] ) + ( b3 * d ) ) + ( alpha * c03 );
		}
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a2 = A[ pa2 + ka1 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa3 + ka1 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
			c11 = ( b1 * d ) + ( alpha * c11 );
			c12 = ( b2 * d ) + ( alpha * c12 );
			c13 = ( b3 * d ) + ( alpha * c13 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
			c11 = ( ( beta * C[ q1 + rs1 ] ) + ( b1 * d ) ) + ( alpha * c11 );
			c12 = ( ( beta * C[ q2 + rs1 ] ) + ( b2 * d ) ) + ( alpha * c12 );
			c13 = ( ( beta * C[ q3 + rs1 ] ) + ( b3 * d ) ) + ( alpha * c13 );
		}
		a0 = A[ pa1 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a3 = A[ pa3 + ka2 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
			c21 = ( b1 * d ) + ( alpha * c21 );
			c22 = ( b2 * d ) + ( alpha * c22 );
			c23 = ( b3 * d ) + ( alpha * c23 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
			c21 = ( ( beta * C[ q1 + rs2 ] ) + ( b1 * d ) ) + ( alpha * c21 );
			c22 = ( ( beta * C[ q2 + rs2 ] ) + ( b2 * d ) ) + ( alpha * c22 );
			c23 = ( ( beta * C[ q3 + rs2 ] ) + ( b3 * d ) ) + ( alpha * c23 );
		}
		a0 = A[ pa2 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa2 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
			c31 = ( b1 * d ) + ( alpha * c31 );
			c32 = ( b2 * d ) + ( alpha * c32 );
			c33 = ( b3 * d ) + ( alpha * c33 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
			c31 = ( ( beta * C[ q1 + rs3 ] ) + ( b1 * d ) ) + ( alpha * c31 );
			c32 = ( ( beta * C[ q2 + rs3 ] ) + ( b2 * d ) ) + ( alpha * c32 );
			c33 = ( ( beta * C[ q3 + rs3 ] ) + ( b3 * d ) ) + ( alpha * c33 );
		}
		a0 = A[ pa3 + ka0 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa3 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa3 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		// Axpy part, l >= i+4 ascending, along rows i..i+3 of A:
		for ( l = i + 4, pak = l * sac, pbk = l * sbr; l < M; l++, pak += sac, pbk += sbr ) {
			a0 = A[ pr0 + pak ]; a1 = A[ pr1 + pak ]; a2 = A[ pr2 + pak ]; a3 = A[ pr3 + pak ];
			b0 = alpha * B[ pb0 + pbk ]; b1 = alpha * B[ pb1 + pbk ]; b2 = alpha * B[ pb2 + pbk ]; b3 = alpha * B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Computes rows `i..i+3` of C for the column tiles `j0..j1-1` (4x4 tiles) (side = 'left', lower triangle), each element whole: the dot part (raw `B`), the combine with `beta*C`, and the axpy part, with `alpha*B` formed in the tile.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
*/
function leftFullLower( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, pb0, pb1, pb2, pb3, q0, q1, q2, q3;
	let j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	// Rows i..i+3 of A:
	const pr0 = oa + ka0;
	const pr1 = oa + ka1;
	const pr2 = oa + ka2;
	const pr3 = oa + ka3;

	for ( j = j0; j < j1; j += 4 ) {
		pb0 = ob + ( j * sbc );
		pb1 = pb0 + sbc;
		pb2 = pb1 + sbc;
		pb3 = pb2 + sbc;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0;
		c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0;
		c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0;
		c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		// Diagonal block, dot terms (rows above l'), l' = 1..3 ascending:
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka1 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka2 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa1 + ka2 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		a0 = A[ pa0 + ka3 ]; c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
		a1 = A[ pa1 + ka3 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa2 + ka3 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		// Dot part, l >= i+4:
		for ( l = i + 4, pak = l * sar, pbk = l * sbr; l < M; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		// Diagonal block, l' = 3..0: combine (row l'), axpy terms (rows below l'):
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
			c31 = ( b1 * d ) + ( alpha * c31 );
			c32 = ( b2 * d ) + ( alpha * c32 );
			c33 = ( b3 * d ) + ( alpha * c33 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
			c31 = ( ( beta * C[ q1 + rs3 ] ) + ( b1 * d ) ) + ( alpha * c31 );
			c32 = ( ( beta * C[ q2 + rs3 ] ) + ( b2 * d ) ) + ( alpha * c32 );
			c33 = ( ( beta * C[ q3 + rs3 ] ) + ( b3 * d ) ) + ( alpha * c33 );
		}
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
			c21 = ( b1 * d ) + ( alpha * c21 );
			c22 = ( b2 * d ) + ( alpha * c22 );
			c23 = ( b3 * d ) + ( alpha * c23 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
			c21 = ( ( beta * C[ q1 + rs2 ] ) + ( b1 * d ) ) + ( alpha * c21 );
			c22 = ( ( beta * C[ q2 + rs2 ] ) + ( b2 * d ) ) + ( alpha * c22 );
			c23 = ( ( beta * C[ q3 + rs2 ] ) + ( b3 * d ) ) + ( alpha * c23 );
		}
		a3 = A[ pa2 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
			c11 = ( b1 * d ) + ( alpha * c11 );
			c12 = ( b2 * d ) + ( alpha * c12 );
			c13 = ( b3 * d ) + ( alpha * c13 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
			c11 = ( ( beta * C[ q1 + rs1 ] ) + ( b1 * d ) ) + ( alpha * c11 );
			c12 = ( ( beta * C[ q2 + rs1 ] ) + ( b2 * d ) ) + ( alpha * c12 );
			c13 = ( ( beta * C[ q3 + rs1 ] ) + ( b3 * d ) ) + ( alpha * c13 );
		}
		a2 = A[ pa1 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa1 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
		b0 *= alpha; b1 *= alpha; b2 *= alpha; b3 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
			c01 = ( b1 * d ) + ( alpha * c01 );
			c02 = ( b2 * d ) + ( alpha * c02 );
			c03 = ( b3 * d ) + ( alpha * c03 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
			c01 = ( ( beta * C[ q1 ] ) + ( b1 * d ) ) + ( alpha * c01 );
			c02 = ( ( beta * C[ q2 ] ) + ( b2 * d ) ) + ( alpha * c02 );
			c03 = ( ( beta * C[ q3 ] ) + ( b3 * d ) ) + ( alpha * c03 );
		}
		a1 = A[ pa0 + ka1 ]; c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
		a2 = A[ pa0 + ka2 ]; c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
		a3 = A[ pa0 + ka3 ]; c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		// Axpy part, l < i descending, along rows i..i+3 of A:
		for ( l = i - 1, pak = l * sac, pbk = l * sbr; l >= 0; l--, pak -= sac, pbk -= sbr ) {
			a0 = A[ pr0 + pak ]; a1 = A[ pr1 + pak ]; a2 = A[ pr2 + pak ]; a3 = A[ pr3 + pak ];
			b0 = alpha * B[ pb0 + pbk ]; b1 = alpha * B[ pb1 + pbk ]; b2 = alpha * B[ pb2 + pbk ]; b3 = alpha * B[ pb3 + pbk ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Computes rows `i..i+3` of C for column `j0` (a 4x1 tile) (side = 'left', upper triangle), each element whole: the dot part (raw `B`), the combine with `beta*C`, and the axpy part, with `alpha*B` formed in the tile.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..` ascending.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
*/
function leftFullUpperCol( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, pb0, q0, j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	// Rows i..i+3 of A:
	const pr0 = oa + ka0;
	const pr1 = oa + ka1;
	const pr2 = oa + ka2;
	const pr3 = oa + ka3;

	for ( j = j0; j < j1; j += 1 ) {
		pb0 = ob + ( j * sbc );
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = 0.0;
		c10 = 0.0;
		c20 = 0.0;
		c30 = 0.0;
		// Dot part, l < i:
		for ( l = 0, pak = l * sar, pbk = l * sbr; l < i; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		// Diagonal block, l' = 0..3: dot terms (rows below l'), combine (row l'), axpy terms (rows above l'):
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a1 = A[ pa1 + ka0 ]; c10 += b0 * a1;
		a2 = A[ pa2 + ka0 ]; c20 += b0 * a2;
		a3 = A[ pa3 + ka0 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
		}
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a2 = A[ pa2 + ka1 ]; c20 += b0 * a2;
		a3 = A[ pa3 + ka1 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
		}
		a0 = A[ pa1 + ka0 ]; c00 += b0 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a3 = A[ pa3 + ka2 ]; c30 += b0 * a3;
		b0 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
		}
		a0 = A[ pa2 + ka0 ]; c00 += b0 * a0;
		a1 = A[ pa2 + ka1 ]; c10 += b0 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
		}
		a0 = A[ pa3 + ka0 ]; c00 += b0 * a0;
		a1 = A[ pa3 + ka1 ]; c10 += b0 * a1;
		a2 = A[ pa3 + ka2 ]; c20 += b0 * a2;
		// Axpy part, l >= i+4 ascending, along rows i..i+3 of A:
		for ( l = i + 4, pak = l * sac, pbk = l * sbr; l < M; l++, pak += sac, pbk += sbr ) {
			a0 = A[ pr0 + pak ]; a1 = A[ pr1 + pak ]; a2 = A[ pr2 + pak ]; a3 = A[ pr3 + pak ];
			b0 = alpha * B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Computes rows `i..i+3` of C for column `j0` (a 4x1 tile) (side = 'left', lower triangle), each element whole: the dot part (raw `B`), the combine with `beta*C`, and the axpy part, with `alpha*B` formed in the tile.
*
* ## Notes
*
* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`.
*
* @private
* @param {NonNegativeInteger} M - order of A
* @param {number} alpha - scalar multiplier for A*B
* @param {Float64Array} A - symmetric matrix (stored triangle only)
* @param {integer} sar - stride between rows of A
* @param {integer} sac - stride between columns of A
* @param {NonNegativeInteger} oa - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
*/
function leftFullLowerCol( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, pb0, q0, j, l, pak, pbk, d;

	const bz = ( beta === 0.0 );
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):
	const pa0 = oa + ( i * sac );
	const pa1 = pa0 + sac;
	const pa2 = pa1 + sac;
	const pa3 = pa2 + sac;
	const ka0 = i * sar;
	const ka1 = ka0 + sar;
	const ka2 = ka1 + sar;
	const ka3 = ka2 + sar;

	// Rows i..i+3 of A:
	const pr0 = oa + ka0;
	const pr1 = oa + ka1;
	const pr2 = oa + ka2;
	const pr3 = oa + ka3;

	for ( j = j0; j < j1; j += 1 ) {
		pb0 = ob + ( j * sbc );
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = 0.0;
		c10 = 0.0;
		c20 = 0.0;
		c30 = 0.0;
		// Diagonal block, dot terms (rows above l'), l' = 1..3 ascending:
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka1 ]; c00 += b0 * a0;
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka2 ]; c00 += b0 * a0;
		a1 = A[ pa1 + ka2 ]; c10 += b0 * a1;
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		a0 = A[ pa0 + ka3 ]; c00 += b0 * a0;
		a1 = A[ pa1 + ka3 ]; c10 += b0 * a1;
		a2 = A[ pa2 + ka3 ]; c20 += b0 * a2;
		// Dot part, l >= i+4:
		for ( l = i + 4, pak = l * sar, pbk = l * sbr; l < M; l++, pak += sar, pbk += sbr ) {
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		// Diagonal block, l' = 3..0: combine (row l'), axpy terms (rows below l'):
		pbk = ( i + 3 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa3 + ka3 ];
		if ( bz ) {
			c30 = ( b0 * d ) + ( alpha * c30 );
		} else {
			c30 = ( ( beta * C[ q0 + rs3 ] ) + ( b0 * d ) ) + ( alpha * c30 );
		}
		pbk = ( i + 2 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa2 + ka2 ];
		if ( bz ) {
			c20 = ( b0 * d ) + ( alpha * c20 );
		} else {
			c20 = ( ( beta * C[ q0 + rs2 ] ) + ( b0 * d ) ) + ( alpha * c20 );
		}
		a3 = A[ pa2 + ka3 ]; c30 += b0 * a3;
		pbk = ( i + 1 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa1 + ka1 ];
		if ( bz ) {
			c10 = ( b0 * d ) + ( alpha * c10 );
		} else {
			c10 = ( ( beta * C[ q0 + rs1 ] ) + ( b0 * d ) ) + ( alpha * c10 );
		}
		a2 = A[ pa1 + ka2 ]; c20 += b0 * a2;
		a3 = A[ pa1 + ka3 ]; c30 += b0 * a3;
		pbk = ( i + 0 ) * sbr;
		b0 = B[ pb0 + pbk ];
		b0 *= alpha;
		d = A[ pa0 + ka0 ];
		if ( bz ) {
			c00 = ( b0 * d ) + ( alpha * c00 );
		} else {
			c00 = ( ( beta * C[ q0 ] ) + ( b0 * d ) ) + ( alpha * c00 );
		}
		a1 = A[ pa0 + ka1 ]; c10 += b0 * a1;
		a2 = A[ pa0 + ka2 ]; c20 += b0 * a2;
		a3 = A[ pa0 + ka3 ]; c30 += b0 * a3;
		// Axpy part, l < i descending, along rows i..i+3 of A:
		for ( l = i - 1, pak = l * sac, pbk = l * sbr; l >= 0; l--, pak -= sac, pbk -= sbr ) {
			a0 = A[ pr0 + pak ]; a1 = A[ pr1 + pak ]; a2 = A[ pr2 + pak ]; a3 = A[ pr3 + pak ];
			b0 = alpha * B[ pb0 + pbk ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Accumulates the axpy terms `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = lo..hi-1` ascending into rows `i..i+3` of C, columns `j0..j1-1` (4x4 tiles) (side = 'left', upper triangle).
*
* ## Notes
*
* -   `PA` holds `A(i+r,l)` interleaved by `l` from `lo`; `PB` holds `alpha*B(l,j)` for the K-panel from `kc`, four columns interleaved by `l`, each 4-column tile at `(j-jc)*KC`. C is stored between panels and reloaded, which is exact.
*
* @private
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tiles (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
* @param {NonNegativeInteger} jc - first column of the panel held in `PB`
* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`
* @param {NonNegativeInteger} lo - first l
* @param {NonNegativeInteger} hi - end l (exclusive)
*/
function leftTailUpper( C, scr, scc, oc, i, j0, j1, jc, kc, lo, hi ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, q0, q1, q2, q3, j, l, pa, pb;

	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( j = j0; j < j1; j += 4 ) {
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = C[ q0 ]; c01 = C[ q1 ]; c02 = C[ q2 ]; c03 = C[ q3 ];
		c10 = C[ q0 + rs1 ]; c11 = C[ q1 + rs1 ]; c12 = C[ q2 + rs1 ]; c13 = C[ q3 + rs1 ];
		c20 = C[ q0 + rs2 ]; c21 = C[ q1 + rs2 ]; c22 = C[ q2 + rs2 ]; c23 = C[ q3 + rs2 ];
		c30 = C[ q0 + rs3 ]; c31 = C[ q1 + rs3 ]; c32 = C[ q2 + rs3 ]; c33 = C[ q3 + rs3 ];
		for ( l = lo, pa = 0, pb = ( ( j - jc ) * KC ) + ( ( lo - kc ) * 4 ); l < hi; l++, pa += 4, pb += 4 ) {
			a0 = PA[ pa ]; a1 = PA[ pa + 1 ]; a2 = PA[ pa + 2 ]; a3 = PA[ pa + 3 ];
			b0 = PB[ pb ]; b1 = PB[ pb + 1 ]; b2 = PB[ pb + 2 ]; b3 = PB[ pb + 3 ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Accumulates the axpy terms `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = hi-1` down to `lo` into rows `i..i+3` of C, columns `j0..j1-1` (4x4 tiles) (side = 'left', lower triangle).
*
* ## Notes
*
* -   `PA` holds `A(i+r,l)` interleaved by `l` from `lo`; `PB` holds `alpha*B(l,j)` for the K-panel from `kc`, four columns interleaved by `l`, each 4-column tile at `(j-jc)*KC`. C is stored between panels and reloaded, which is exact.
*
* @private
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tiles (multiple of 4)
* @param {NonNegativeInteger} j0 - first column (multiple of 4)
* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` a multiple of 4)
* @param {NonNegativeInteger} jc - first column of the panel held in `PB`
* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`
* @param {NonNegativeInteger} lo - first l
* @param {NonNegativeInteger} hi - end l (exclusive)
*/
function leftTailLower( C, scr, scc, oc, i, j0, j1, jc, kc, lo, hi ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, q0, q1, q2, q3, j, l, pa, pb;

	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( j = j0; j < j1; j += 4 ) {
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		c00 = C[ q0 ]; c01 = C[ q1 ]; c02 = C[ q2 ]; c03 = C[ q3 ];
		c10 = C[ q0 + rs1 ]; c11 = C[ q1 + rs1 ]; c12 = C[ q2 + rs1 ]; c13 = C[ q3 + rs1 ];
		c20 = C[ q0 + rs2 ]; c21 = C[ q1 + rs2 ]; c22 = C[ q2 + rs2 ]; c23 = C[ q3 + rs2 ];
		c30 = C[ q0 + rs3 ]; c31 = C[ q1 + rs3 ]; c32 = C[ q2 + rs3 ]; c33 = C[ q3 + rs3 ];
		for ( l = hi - 1, pa = ( hi - 1 - lo ) * 4, pb = ( ( j - jc ) * KC ) + ( ( hi - 1 - kc ) * 4 ); l >= lo; l--, pa -= 4, pb -= 4 ) {
			a0 = PA[ pa ]; a1 = PA[ pa + 1 ]; a2 = PA[ pa + 2 ]; a3 = PA[ pa + 3 ];
			b0 = PB[ pb ]; b1 = PB[ pb + 1 ]; b2 = PB[ pb + 2 ]; b3 = PB[ pb + 3 ];
			c00 += b0 * a0; c01 += b1 * a0; c02 += b2 * a0; c03 += b3 * a0;
			c10 += b0 * a1; c11 += b1 * a1; c12 += b2 * a1; c13 += b3 * a1;
			c20 += b0 * a2; c21 += b1 * a2; c22 += b2 * a2; c23 += b3 * a2;
			c30 += b0 * a3; c31 += b1 * a3; c32 += b2 * a3; c33 += b3 * a3;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Accumulates the axpy terms `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = lo..hi-1` ascending into rows `i..i+3` of C, column `j0` (a 4x1 tile) (side = 'left', upper triangle).
*
* ## Notes
*
* -   `PA` holds `A(i+r,l)` interleaved by `l` from `lo`; `PB` holds `alpha*B(l,j)` for the K-panel from `kc`, one column at `(j-jc)*KC`. C is stored between panels and reloaded, which is exact.
*
* @private
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tiles (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
* @param {NonNegativeInteger} jc - first column of the panel held in `PB`
* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`
* @param {NonNegativeInteger} lo - first l
* @param {NonNegativeInteger} hi - end l (exclusive)
*/
function leftTailUpperCol( C, scr, scc, oc, i, j0, j1, jc, kc, lo, hi ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, q0, j, l, pa, pb;

	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( j = j0; j < j1; j += 1 ) {
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = C[ q0 ];
		c10 = C[ q0 + rs1 ];
		c20 = C[ q0 + rs2 ];
		c30 = C[ q0 + rs3 ];
		for ( l = lo, pa = 0, pb = ( ( j - jc ) * KC ) + ( ( lo - kc ) * 1 ); l < hi; l++, pa += 4, pb += 1 ) {
			a0 = PA[ pa ]; a1 = PA[ pa + 1 ]; a2 = PA[ pa + 2 ]; a3 = PA[ pa + 3 ];
			b0 = PB[ pb ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Accumulates the axpy terms `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = hi-1` down to `lo` into rows `i..i+3` of C, column `j0` (a 4x1 tile) (side = 'left', lower triangle).
*
* ## Notes
*
* -   `PA` holds `A(i+r,l)` interleaved by `l` from `lo`; `PB` holds `alpha*B(l,j)` for the K-panel from `kc`, one column at `(j-jc)*KC`. C is stored between panels and reloaded, which is exact.
*
* @private
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} i - first row of the tiles (multiple of 4)
* @param {NonNegativeInteger} j0 - column
* @param {NonNegativeInteger} j1 - end column (exclusive)
* @param {NonNegativeInteger} jc - first column of the panel held in `PB`
* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`
* @param {NonNegativeInteger} lo - first l
* @param {NonNegativeInteger} hi - end l (exclusive)
*/
function leftTailLowerCol( C, scr, scc, oc, i, j0, j1, jc, kc, lo, hi ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, a1, a2, a3, b0, q0, j, l, pa, pb;

	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( j = j0; j < j1; j += 1 ) {
		q0 = oc + ( i * scr ) + ( j * scc );
		c00 = C[ q0 ];
		c10 = C[ q0 + rs1 ];
		c20 = C[ q0 + rs2 ];
		c30 = C[ q0 + rs3 ];
		for ( l = hi - 1, pa = ( hi - 1 - lo ) * 4, pb = ( ( j - jc ) * KC ) + ( ( hi - 1 - kc ) * 1 ); l >= lo; l--, pa -= 4, pb -= 1 ) {
			a0 = PA[ pa ]; a1 = PA[ pa + 1 ]; a2 = PA[ pa + 2 ]; a3 = PA[ pa + 3 ];
			b0 = PB[ pb ];
			c00 += b0 * a0;
			c10 += b0 * a1;
			c20 += b0 * a2;
			c30 += b0 * a3;
		}
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Accumulates the K-panel `[kc, kcEnd)` into the 4x4 tiles of C in rows `i0..i1-1` and columns `j..j+3` (side = 'right'), in the reference's order.
*
* ## Notes
*
* -   Element `(i, j+x)`: `c = beta*C + (alpha*A(j+x,j+x))*B(i,j+x)` (on the first panel), then `c += (alpha*S(k,j+x))*B(i,k)` for `k` ascending, skipping `k = j+x`. `PB` holds `alpha*S(k,j+x)` for the panel, interleaved by `k`, and `PD` the `alpha*A(j+x,j+x)`. The 4x4 diagonal block, where each column skips a different `k`, is straight-line code. C is stored between panels and reloaded, which is exact.
*
* @private
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} j - first column of the tile (multiple of 4)
* @param {NonNegativeInteger} kc - panel start (multiple of 4)
* @param {NonNegativeInteger} kcEnd - panel end (exclusive)
* @param {NonNegativeInteger} i0 - first row (multiple of 4)
* @param {NonNegativeInteger} i1 - end row (exclusive; `i1 - i0` a multiple of 4)
*/
function rightTiles( B, sbr, sbc, ob, beta, C, scr, scc, oc, j, kc, kcEnd, i0, i1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, a1, a2, a3, b0, b1, b2, b3, rb0, rb1, rb2, rb3, q0, q1, q2, q3;
	let i, k, pbk, pk;

	const bz = ( beta === 0.0 );
	const first = ( kc === 0 );
	const blk = ( j >= kc && j < kcEnd ); // the diagonal block lies in this panel
	const hi1 = ( j < kcEnd ) ? j : kcEnd;
	const lo2 = ( j + 4 > kc ) ? j + 4 : kc;
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( i = i0; i < i1; i += 4 ) {
		rb0 = ob + ( i * sbr );
		rb1 = rb0 + sbr;
		rb2 = rb1 + sbr;
		rb3 = rb2 + sbr;
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		if ( first ) {
			if ( bz ) {
				pbk = ( j + 0 ) * sbc;
				c00 = PD[ 0 ] * B[ rb0 + pbk ]; c10 = PD[ 0 ] * B[ rb1 + pbk ]; c20 = PD[ 0 ] * B[ rb2 + pbk ]; c30 = PD[ 0 ] * B[ rb3 + pbk ];
				pbk = ( j + 1 ) * sbc;
				c01 = PD[ 1 ] * B[ rb0 + pbk ]; c11 = PD[ 1 ] * B[ rb1 + pbk ]; c21 = PD[ 1 ] * B[ rb2 + pbk ]; c31 = PD[ 1 ] * B[ rb3 + pbk ];
				pbk = ( j + 2 ) * sbc;
				c02 = PD[ 2 ] * B[ rb0 + pbk ]; c12 = PD[ 2 ] * B[ rb1 + pbk ]; c22 = PD[ 2 ] * B[ rb2 + pbk ]; c32 = PD[ 2 ] * B[ rb3 + pbk ];
				pbk = ( j + 3 ) * sbc;
				c03 = PD[ 3 ] * B[ rb0 + pbk ]; c13 = PD[ 3 ] * B[ rb1 + pbk ]; c23 = PD[ 3 ] * B[ rb2 + pbk ]; c33 = PD[ 3 ] * B[ rb3 + pbk ];
			} else {
				pbk = ( j + 0 ) * sbc;
				c00 = ( beta * C[ q0 ] ) + ( PD[ 0 ] * B[ rb0 + pbk ] );
				c10 = ( beta * C[ q0 + rs1 ] ) + ( PD[ 0 ] * B[ rb1 + pbk ] );
				c20 = ( beta * C[ q0 + rs2 ] ) + ( PD[ 0 ] * B[ rb2 + pbk ] );
				c30 = ( beta * C[ q0 + rs3 ] ) + ( PD[ 0 ] * B[ rb3 + pbk ] );
				pbk = ( j + 1 ) * sbc;
				c01 = ( beta * C[ q1 ] ) + ( PD[ 1 ] * B[ rb0 + pbk ] );
				c11 = ( beta * C[ q1 + rs1 ] ) + ( PD[ 1 ] * B[ rb1 + pbk ] );
				c21 = ( beta * C[ q1 + rs2 ] ) + ( PD[ 1 ] * B[ rb2 + pbk ] );
				c31 = ( beta * C[ q1 + rs3 ] ) + ( PD[ 1 ] * B[ rb3 + pbk ] );
				pbk = ( j + 2 ) * sbc;
				c02 = ( beta * C[ q2 ] ) + ( PD[ 2 ] * B[ rb0 + pbk ] );
				c12 = ( beta * C[ q2 + rs1 ] ) + ( PD[ 2 ] * B[ rb1 + pbk ] );
				c22 = ( beta * C[ q2 + rs2 ] ) + ( PD[ 2 ] * B[ rb2 + pbk ] );
				c32 = ( beta * C[ q2 + rs3 ] ) + ( PD[ 2 ] * B[ rb3 + pbk ] );
				pbk = ( j + 3 ) * sbc;
				c03 = ( beta * C[ q3 ] ) + ( PD[ 3 ] * B[ rb0 + pbk ] );
				c13 = ( beta * C[ q3 + rs1 ] ) + ( PD[ 3 ] * B[ rb1 + pbk ] );
				c23 = ( beta * C[ q3 + rs2 ] ) + ( PD[ 3 ] * B[ rb2 + pbk ] );
				c33 = ( beta * C[ q3 + rs3 ] ) + ( PD[ 3 ] * B[ rb3 + pbk ] );
			}
		} else {
			c00 = C[ q0 ]; c01 = C[ q1 ]; c02 = C[ q2 ]; c03 = C[ q3 ];
			c10 = C[ q0 + rs1 ]; c11 = C[ q1 + rs1 ]; c12 = C[ q2 + rs1 ]; c13 = C[ q3 + rs1 ];
			c20 = C[ q0 + rs2 ]; c21 = C[ q1 + rs2 ]; c22 = C[ q2 + rs2 ]; c23 = C[ q3 + rs2 ];
			c30 = C[ q0 + rs3 ]; c31 = C[ q1 + rs3 ]; c32 = C[ q2 + rs3 ]; c33 = C[ q3 + rs3 ];
		}
		for ( k = kc, pk = ( kc - kc ) * 4, pbk = kc * sbc; k < hi1; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ]; a1 = PB[ pk + 1 ]; a2 = PB[ pk + 2 ]; a3 = PB[ pk + 3 ];
			c00 += a0 * b0; c01 += a1 * b0; c02 += a2 * b0; c03 += a3 * b0;
			c10 += a0 * b1; c11 += a1 * b1; c12 += a2 * b1; c13 += a3 * b1;
			c20 += a0 * b2; c21 += a1 * b2; c22 += a2 * b2; c23 += a3 * b2;
			c30 += a0 * b3; c31 += a1 * b3; c32 += a2 * b3; c33 += a3 * b3;
		}
		if ( blk ) {
			// pbk = j*sbc and pk = (j-kc)*4 from the loop above (it stops at k = j)
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a1 = PB[ pk + 1 ]; c01 += a1 * b0; c11 += a1 * b1; c21 += a1 * b2; c31 += a1 * b3;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0; c12 += a2 * b1; c22 += a2 * b2; c32 += a2 * b3;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0; c13 += a3 * b1; c23 += a3 * b2; c33 += a3 * b3;
			pbk = ( j + 1 ) * sbc;
			pk = ( ( j + 1 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0; c10 += a0 * b1; c20 += a0 * b2; c30 += a0 * b3;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0; c12 += a2 * b1; c22 += a2 * b2; c32 += a2 * b3;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0; c13 += a3 * b1; c23 += a3 * b2; c33 += a3 * b3;
			pbk = ( j + 2 ) * sbc;
			pk = ( ( j + 2 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0; c10 += a0 * b1; c20 += a0 * b2; c30 += a0 * b3;
			a1 = PB[ pk + 1 ]; c01 += a1 * b0; c11 += a1 * b1; c21 += a1 * b2; c31 += a1 * b3;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0; c13 += a3 * b1; c23 += a3 * b2; c33 += a3 * b3;
			pbk = ( j + 3 ) * sbc;
			pk = ( ( j + 3 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0; c10 += a0 * b1; c20 += a0 * b2; c30 += a0 * b3;
			a1 = PB[ pk + 1 ]; c01 += a1 * b0; c11 += a1 * b1; c21 += a1 * b2; c31 += a1 * b3;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0; c12 += a2 * b1; c22 += a2 * b2; c32 += a2 * b3;
		}
		for ( k = lo2, pk = ( lo2 - kc ) * 4, pbk = lo2 * sbc; k < kcEnd; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ]; a1 = PB[ pk + 1 ]; a2 = PB[ pk + 2 ]; a3 = PB[ pk + 3 ];
			c00 += a0 * b0; c01 += a1 * b0; c02 += a2 * b0; c03 += a3 * b0;
			c10 += a0 * b1; c11 += a1 * b1; c12 += a2 * b1; c13 += a3 * b1;
			c20 += a0 * b2; c21 += a1 * b2; c22 += a2 * b2; c23 += a3 * b2;
			c30 += a0 * b3; c31 += a1 * b3; c32 += a2 * b3; c33 += a3 * b3;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
		C[ q0 + rs1 ] = c10; C[ q1 + rs1 ] = c11; C[ q2 + rs1 ] = c12; C[ q3 + rs1 ] = c13;
		C[ q0 + rs2 ] = c20; C[ q1 + rs2 ] = c21; C[ q2 + rs2 ] = c22; C[ q3 + rs2 ] = c23;
		C[ q0 + rs3 ] = c30; C[ q1 + rs3 ] = c31; C[ q2 + rs3 ] = c32; C[ q3 + rs3 ] = c33;
	}
}

/**
* Accumulates the K-panel `[kc, kcEnd)` into rows `i0..i1-1` of C, one at a time, in columns `j..j+3` (side = 'right'), in the reference's order.
*
* ## Notes
*
* -   The same order as `rightTiles`, for the rows or columns left over from the 4x4 tiles.
*
* @private
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} j - first column of the tile (multiple of 4)
* @param {NonNegativeInteger} kc - panel start (multiple of 4)
* @param {NonNegativeInteger} kcEnd - panel end (exclusive)
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - end row (exclusive)
*/
function rightRows( B, sbr, sbc, ob, beta, C, scr, scc, oc, j, kc, kcEnd, i0, i1 ) {
	let c00, c01, c02, c03, a0, a1, a2, a3, b0, rb0, q0, q1, q2, q3, i, k;
	let pbk, pk;

	const bz = ( beta === 0.0 );
	const first = ( kc === 0 );
	const blk = ( j >= kc && j < kcEnd ); // the diagonal block lies in this panel
	const hi1 = ( j < kcEnd ) ? j : kcEnd;
	const lo2 = ( j + 4 > kc ) ? j + 4 : kc;

	for ( i = i0; i < i1; i++ ) {
		rb0 = ob + ( i * sbr );
		q0 = oc + ( i * scr ) + ( j * scc );
		q1 = q0 + scc;
		q2 = q1 + scc;
		q3 = q2 + scc;
		if ( first ) {
			if ( bz ) {
				pbk = ( j + 0 ) * sbc;
				c00 = PD[ 0 ] * B[ rb0 + pbk ];
				pbk = ( j + 1 ) * sbc;
				c01 = PD[ 1 ] * B[ rb0 + pbk ];
				pbk = ( j + 2 ) * sbc;
				c02 = PD[ 2 ] * B[ rb0 + pbk ];
				pbk = ( j + 3 ) * sbc;
				c03 = PD[ 3 ] * B[ rb0 + pbk ];
			} else {
				pbk = ( j + 0 ) * sbc;
				c00 = ( beta * C[ q0 ] ) + ( PD[ 0 ] * B[ rb0 + pbk ] );
				pbk = ( j + 1 ) * sbc;
				c01 = ( beta * C[ q1 ] ) + ( PD[ 1 ] * B[ rb0 + pbk ] );
				pbk = ( j + 2 ) * sbc;
				c02 = ( beta * C[ q2 ] ) + ( PD[ 2 ] * B[ rb0 + pbk ] );
				pbk = ( j + 3 ) * sbc;
				c03 = ( beta * C[ q3 ] ) + ( PD[ 3 ] * B[ rb0 + pbk ] );
			}
		} else {
			c00 = C[ q0 ]; c01 = C[ q1 ]; c02 = C[ q2 ]; c03 = C[ q3 ];
		}
		for ( k = kc, pk = ( kc - kc ) * 4, pbk = kc * sbc; k < hi1; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ]; a1 = PB[ pk + 1 ]; a2 = PB[ pk + 2 ]; a3 = PB[ pk + 3 ];
			c00 += a0 * b0; c01 += a1 * b0; c02 += a2 * b0; c03 += a3 * b0;
		}
		if ( blk ) {
			// pbk = j*sbc and pk = (j-kc)*4 from the loop above (it stops at k = j)
			b0 = B[ rb0 + pbk ];
			a1 = PB[ pk + 1 ]; c01 += a1 * b0;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0;
			pbk = ( j + 1 ) * sbc;
			pk = ( ( j + 1 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0;
			pbk = ( j + 2 ) * sbc;
			pk = ( ( j + 2 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0;
			a1 = PB[ pk + 1 ]; c01 += a1 * b0;
			a3 = PB[ pk + 3 ]; c03 += a3 * b0;
			pbk = ( j + 3 ) * sbc;
			pk = ( ( j + 3 ) - kc ) * 4;
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ]; c00 += a0 * b0;
			a1 = PB[ pk + 1 ]; c01 += a1 * b0;
			a2 = PB[ pk + 2 ]; c02 += a2 * b0;
		}
		for ( k = lo2, pk = ( lo2 - kc ) * 4, pbk = lo2 * sbc; k < kcEnd; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ]; a1 = PB[ pk + 1 ]; a2 = PB[ pk + 2 ]; a3 = PB[ pk + 3 ];
			c00 += a0 * b0; c01 += a1 * b0; c02 += a2 * b0; c03 += a3 * b0;
		}
		C[ q0 ] = c00; C[ q1 ] = c01; C[ q2 ] = c02; C[ q3 ] = c03;
	}
}

/**
* Accumulates the K-panel `[kc, kcEnd)` into the 4x1 tiles of C in rows `i0..i1-1` and column `j` (side = 'right'), in the reference's order.
*
* ## Notes
*
* -   The same order as `rightTiles`, for the rows or columns left over from the 4x4 tiles.
*
* @private
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} j - column
* @param {NonNegativeInteger} kc - panel start (multiple of 4)
* @param {NonNegativeInteger} kcEnd - panel end (exclusive)
* @param {NonNegativeInteger} i0 - first row (multiple of 4)
* @param {NonNegativeInteger} i1 - end row (exclusive; `i1 - i0` a multiple of 4)
*/
function rightCol( B, sbr, sbc, ob, beta, C, scr, scc, oc, j, kc, kcEnd, i0, i1 ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c10, c20, c30, a0, b0, b1, b2, b3, rb0, rb1, rb2, rb3, q0, i, k;
	let pbk, pk;

	const bz = ( beta === 0.0 );
	const first = ( kc === 0 );
	const hi1 = ( j < kcEnd ) ? j : kcEnd;
	const lo2 = ( j + 1 > kc ) ? j + 1 : kc;
	const rs1 = scr;
	const rs2 = 2 * scr;
	const rs3 = 3 * scr;

	for ( i = i0; i < i1; i += 4 ) {
		rb0 = ob + ( i * sbr );
		rb1 = rb0 + sbr;
		rb2 = rb1 + sbr;
		rb3 = rb2 + sbr;
		q0 = oc + ( i * scr ) + ( j * scc );
		if ( first ) {
			if ( bz ) {
				pbk = ( j + 0 ) * sbc;
				c00 = PD[ 0 ] * B[ rb0 + pbk ]; c10 = PD[ 0 ] * B[ rb1 + pbk ]; c20 = PD[ 0 ] * B[ rb2 + pbk ]; c30 = PD[ 0 ] * B[ rb3 + pbk ];
			} else {
				pbk = ( j + 0 ) * sbc;
				c00 = ( beta * C[ q0 ] ) + ( PD[ 0 ] * B[ rb0 + pbk ] );
				c10 = ( beta * C[ q0 + rs1 ] ) + ( PD[ 0 ] * B[ rb1 + pbk ] );
				c20 = ( beta * C[ q0 + rs2 ] ) + ( PD[ 0 ] * B[ rb2 + pbk ] );
				c30 = ( beta * C[ q0 + rs3 ] ) + ( PD[ 0 ] * B[ rb3 + pbk ] );
			}
		} else {
			c00 = C[ q0 ];
			c10 = C[ q0 + rs1 ];
			c20 = C[ q0 + rs2 ];
			c30 = C[ q0 + rs3 ];
		}
		for ( k = kc, pk = ( kc - kc ) * 4, pbk = kc * sbc; k < hi1; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ];
			c00 += a0 * b0;
			c10 += a0 * b1;
			c20 += a0 * b2;
			c30 += a0 * b3;
		}
		for ( k = lo2, pk = ( lo2 - kc ) * 4, pbk = lo2 * sbc; k < kcEnd; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ]; b1 = B[ rb1 + pbk ]; b2 = B[ rb2 + pbk ]; b3 = B[ rb3 + pbk ];
			a0 = PB[ pk + 0 ];
			c00 += a0 * b0;
			c10 += a0 * b1;
			c20 += a0 * b2;
			c30 += a0 * b3;
		}
		C[ q0 ] = c00;
		C[ q0 + rs1 ] = c10;
		C[ q0 + rs2 ] = c20;
		C[ q0 + rs3 ] = c30;
	}
}

/**
* Accumulates the K-panel `[kc, kcEnd)` into rows `i0..i1-1` of C, one at a time, in column `j` (side = 'right'), in the reference's order.
*
* ## Notes
*
* -   The same order as `rightTiles`, for the rows or columns left over from the 4x4 tiles.
*
* @private
* @param {Float64Array} B - input matrix
* @param {integer} sbr - stride between rows of B
* @param {integer} sbc - stride between columns of B
* @param {NonNegativeInteger} ob - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} scr - stride between rows of C
* @param {integer} scc - stride between columns of C
* @param {NonNegativeInteger} oc - index offset for C
* @param {NonNegativeInteger} j - column
* @param {NonNegativeInteger} kc - panel start (multiple of 4)
* @param {NonNegativeInteger} kcEnd - panel end (exclusive)
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - end row (exclusive)
*/
function rightElem( B, sbr, sbc, ob, beta, C, scr, scc, oc, j, kc, kcEnd, i0, i1 ) {
	let c00, a0, b0, rb0, q0, i, k, pbk, pk;

	const bz = ( beta === 0.0 );
	const first = ( kc === 0 );
	const hi1 = ( j < kcEnd ) ? j : kcEnd;
	const lo2 = ( j + 1 > kc ) ? j + 1 : kc;

	for ( i = i0; i < i1; i++ ) {
		rb0 = ob + ( i * sbr );
		q0 = oc + ( i * scr ) + ( j * scc );
		if ( first ) {
			if ( bz ) {
				pbk = ( j + 0 ) * sbc;
				c00 = PD[ 0 ] * B[ rb0 + pbk ];
			} else {
				pbk = ( j + 0 ) * sbc;
				c00 = ( beta * C[ q0 ] ) + ( PD[ 0 ] * B[ rb0 + pbk ] );
			}
		} else {
			c00 = C[ q0 ];
		}
		for ( k = kc, pk = ( kc - kc ) * 4, pbk = kc * sbc; k < hi1; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ];
			c00 += a0 * b0;
		}
		for ( k = lo2, pk = ( lo2 - kc ) * 4, pbk = lo2 * sbc; k < kcEnd; k++, pk += 4, pbk += sbc ) {
			b0 = B[ rb0 + pbk ];
			a0 = PB[ pk + 0 ];
			c00 += a0 * b0;
		}
		C[ q0 ] = c00;
	}
}


// MAIN //

/**
* Performs one of the matrix-matrix operations C := α·A·B + β·C, or C := α·B·A + β·C.
*
* ## Notes
*
* -   Each element of C is computed in the reference's order. With `side = 'left'`, element `C(i,j)` is a dot part (`B(k,j)*A(k,i)` over the stored side of row `i`, from zero), a combine `beta*C + (alpha*B(i,j))*A(i,i) + alpha*dot`, and an axpy part (`(alpha*B(l,j))*A(i,l)` over the other side: ascending for `upper`, descending for `lower`). With `side = 'right'`, it is `beta*C + (alpha*A(j,j))*B(i,j)` followed by `(alpha*A(k,j))*B(i,k)` for `k` ascending, `k != j`.
* -   4x4 register tiles. With `side = 'left'`, the stored triangle is read down the columns of A for the dot part and along its rows for the axpy part, so nothing is mirrored. Up to `SMALLM` rows, each tile is computed whole in one pass (`leftFull*`, `alpha*B` formed in the tile). Above that, the dot part, the combine and the 4x4 diagonal block run in one pass per row group (`leftHead*`), and the axpy part in a second pass over K-panels (`leftTail*`, with rows of A packed into `PA` and `alpha*B` for the column panel into `PB`); C is stored between the passes and panels and reloaded, which is exact. With `side = 'right'`, the whole element is an axpy chain: `alpha*A` is packed into `PB` per K-panel and the tile is a dgemm-style kernel (`rightTiles`).
* -   Rows and columns left over from the 4x4 tiles run 1x4, 4x1 and 1x1 versions of the same kernels (`leftRow`, `elemLeft`, `*Col`, `rightRows`, `rightElem`); shapes with fewer than 4 rows or columns run the reference loops.
*
* @private
* @param {OperationSide} side - 'left' if A is on the left, 'right' if A is on the right
* @param {MatrixTriangle} uplo - 'upper' or 'lower', specifies which triangle of A is stored
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {number} alpha - scalar multiplier for A*B or B*A
* @param {Float64Array} A - symmetric matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
* @returns {Float64Array} `C`
*/
function dsymm( side, uplo, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let jc, jcEnd, jt, kc, kcEnd, ic, icEnd, i, j, k, l, x, w, p, q, lo, hi, s, kTop;

	if ( M === 0 || N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return C;
	}

	// When alpha is zero, just scale C
	if ( alpha === 0.0 ) {
		if ( beta === 0.0 ) {
			for ( j = 0; j < N; j++ ) {
				ic = offsetC + ( j * strideC2 );
				for ( i = 0; i < M; i++ ) {
					C[ ic ] = 0.0;
					ic += strideC1;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				ic = offsetC + ( j * strideC2 );
				for ( i = 0; i < M; i++ ) {
					C[ ic ] *= beta;
					ic += strideC1;
				}
			}
		}
		return C;
	}

	const upper = ( uplo === 'upper' );

	if ( side === 'left' ) {
		// C := alpha*A*B + beta*C
		if ( M < SMALL || N < SMALL ) {
			refLeft( upper, M, 0, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC );
			return C;
		}
		const mb = M - ( M % 4 );
		const nb = N - ( N % 4 );
		for ( jc = 0; jc < N; jc += NC ) {
			jcEnd = ( jc + NC > N ) ? N : jc + NC;
			jt = ( jcEnd < nb ) ? jcEnd : nb; // end of the 4-column tiles; the leftover columns follow, one at a time

			// Dot part, combine and diagonal block, per 4-row group:
			for ( i = 0; i < mb; i += 4 ) {
				if ( M <= SMALLM ) {
					// Small: the whole element in one pass, alpha*B formed in the tile (packing would not pay for itself)
					if ( upper ) {
						if ( jc < jt ) {
							leftFullUpper( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, jc, jt );
						}
						for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
							leftFullUpperCol( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j, j + 1 );
						}
					} else {
						if ( jc < jt ) {
							leftFullLower( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, jc, jt );
						}
						for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
							leftFullLowerCol( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j, j + 1 );
						}
					}
				} else if ( upper ) {
					if ( jc < jt ) {
						leftHeadUpper( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, jc, jt );
					}
					for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
						leftHeadUpperCol( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j, j + 1 );
					}
				} else {
					if ( jc < jt ) {
						leftHeadLower( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, jc, jt );
					}
					for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
						leftHeadLowerCol( M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j, j + 1 );
					}
				}
			}

			// Axpy part, by K-panels: ascending (upper) or descending (lower):
			kTop = ( M <= SMALLM ) ? -1 : ( M - 1 ) - ( ( M - 1 ) % KC );
			for ( s = 0; s <= kTop; s += KC ) {
				kc = ( upper ) ? s : kTop - s;
				kcEnd = ( kc + KC > M ) ? M : kc + KC;

				// Range of l the row groups take from this panel (upper: l >= i+4; lower: l < i):
				if ( upper ) {
					lo = ( kc > 4 ) ? kc : 4;
					hi = kcEnd;
				} else {
					lo = kc;
					hi = ( mb - 4 < kcEnd ) ? mb - 4 : kcEnd;
				}
				if ( lo >= hi ) {
					continue;
				}

				// TEMP1 = ALPHA*B(l,j) for the panel: 4-column tiles interleaved by l, then the leftover columns:
				for ( j = jc; j < jcEnd; j += w ) {
					w = ( j < nb ) ? 4 : 1;
					for ( x = 0; x < w; x++ ) {
						p = offsetB + ( ( j + x ) * strideB2 ) + ( lo * strideB1 );
						q = ( ( j - jc ) * KC ) + ( ( lo - kc ) * w ) + x;
						for ( l = lo; l < hi; l++ ) {
							PB[ q ] = alpha * B[ p ];
							p += strideB1;
							q += w;
						}
					}
				}

				for ( i = 0; i < mb; i += 4 ) {
					if ( upper ) {
						lo = ( i + 4 > kc ) ? i + 4 : kc;
						hi = kcEnd;
					} else {
						lo = kc;
						hi = ( i < kcEnd ) ? i : kcEnd;
					}
					if ( lo >= hi ) {
						continue;
					}

					// A(i+r,l), interleaved by l:
					for ( x = 0; x < 4; x++ ) {
						p = offsetA + ( ( i + x ) * strideA1 ) + ( lo * strideA2 );
						q = x;
						for ( l = lo; l < hi; l++ ) {
							PA[ q ] = A[ p ];
							p += strideA2;
							q += 4;
						}
					}
					if ( upper ) {
						if ( jc < jt ) {
							leftTailUpper( C, strideC1, strideC2, offsetC, i, jc, jt, jc, kc, lo, hi );
						}
						for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
							leftTailUpperCol( C, strideC1, strideC2, offsetC, i, j, j + 1, jc, kc, lo, hi );
						}
					} else {
						if ( jc < jt ) {
							leftTailLower( C, strideC1, strideC2, offsetC, i, jc, jt, jc, kc, lo, hi );
						}
						for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
							leftTailLowerCol( C, strideC1, strideC2, offsetC, i, j, j + 1, jc, kc, lo, hi );
						}
					}
				}
			}

			// Leftover rows:
			for ( i = mb; i < M; i++ ) {
				if ( jc < jt ) {
					leftRow( upper, M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, jc, jt );
				}
				for ( j = ( jt > jc ) ? jt : jc; j < jcEnd; j++ ) {
					elemLeft( upper, M, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, i, j );
				}
			}
		}
		return C;
	}

	// C := alpha*B*A + beta*C
	if ( N < SMALL || M < SMALL ) {
		refRight( upper, N, 0, M, 0, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC );
		return C;
	}
	const mb = M - ( M % 4 );
	const nb = N - ( N % 4 );
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = ( jc + NC > N ) ? N : jc + NC;
		for ( kc = 0; kc < N; kc += KC ) {
			kcEnd = ( kc + KC > N ) ? N : kc + KC;
			for ( ic = 0; ic < mb; ic += MC ) {
				icEnd = ( ic + MC > mb ) ? mb : ic + MC;
				for ( j = jc; j < jcEnd; j += w ) {
					w = ( j < nb ) ? 4 : 1; // 4-column tiles, then the leftover columns one at a time

					// TEMP1 = ALPHA*A(k,j+x) from the stored triangle, interleaved by k:
					for ( x = 0; x < w; x++ ) {
						k = j + x; // the diagonal: the stored triangle is A(k,j+x) on one side and A(j+x,k) on the other
						if ( upper ) {
							s = ( k + 1 < kc ) ? kc : ( ( k + 1 > kcEnd ) ? kcEnd : k + 1 );
						} else {
							s = ( k < kc ) ? kc : ( ( k > kcEnd ) ? kcEnd : k );
						}
						q = x;
						if ( upper ) {
							p = offsetA + ( kc * strideA1 ) + ( k * strideA2 );
							for ( l = kc; l < s; l++ ) {
								PB[ q ] = alpha * A[ p ];
								p += strideA1;
								q += 4;
							}
							p = offsetA + ( k * strideA1 ) + ( s * strideA2 );
							for ( l = s; l < kcEnd; l++ ) {
								PB[ q ] = alpha * A[ p ];
								p += strideA2;
								q += 4;
							}
						} else {
							p = offsetA + ( k * strideA1 ) + ( kc * strideA2 );
							for ( l = kc; l < s; l++ ) {
								PB[ q ] = alpha * A[ p ];
								p += strideA2;
								q += 4;
							}
							p = offsetA + ( s * strideA1 ) + ( k * strideA2 );
							for ( l = s; l < kcEnd; l++ ) {
								PB[ q ] = alpha * A[ p ];
								p += strideA1;
								q += 4;
							}
						}
						if ( kc === 0 ) {
							PD[ x ] = alpha * A[ offsetA + ( k * strideA1 ) + ( k * strideA2 ) ];
						}
					}
					if ( w === 4 ) {
						rightTiles( B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, j, kc, kcEnd, ic, icEnd );
						if ( icEnd === mb && mb < M ) {
							rightRows( B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, j, kc, kcEnd, mb, M );
						}
					} else {
						rightCol( B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, j, kc, kcEnd, ic, icEnd );
						if ( icEnd === mb && mb < M ) {
							rightElem( B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC, j, kc, kcEnd, mb, M );
						}
					}
				}
			}
		}
	}

	return C;
}


// EXPORTS //

export default dsymm;
