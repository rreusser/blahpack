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

// Column factors alpha*B(j+c,l) and alpha*A(j+c,l), c = 0..3, for one 4-column block and one strip of K (interleaved).
// Module-level scratch (16 KiB) reused across calls; safe because the kernel never calls out while the buffer is live:
const W = new Float64Array( 8 * KB );


// FUNCTIONS //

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


/**
* Fills `W` with `alpha*B(j+c,l0+m)` and `alpha*A(j+c,l0+m)`, `c = 0..3`, `m = 0..kl-1`: the values the reference's `TEMP1` and `TEMP2` take for one 4-column block and one strip of `K`.
*
* @private
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} pa - index of `A(j,l0)`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} pb - index of `B(j,l0)`
* @param {NonNegativeInteger} kl - strip length
* @returns {boolean} boolean indicating whether the strip holds a pair `A(j+c,l) = B(j+c,l) = 0`
*/
function fill( alpha, A, ar, ak, pa, B, br, bk, pb, kl ) {
	let x;
	let y;
	let z;
	let q;
	let r;
	let c;
	let m;

	z = false;
	for ( m = 0; m < kl; m++ ) {
		q = pa + ( m * ak );
		r = pb + ( m * bk );
		for ( c = 0; c < 4; c++ ) {
			x = A[ q + ( c * ar ) ];
			y = B[ r + ( c * br ) ];
			if ( x === 0.0 && y === 0.0 ) {
				z = true;
			}
			W[ ( 8 * m ) + ( 2 * c ) ] = alpha * y;
			W[ ( 8 * m ) + ( 2 * c ) + 1 ] = alpha * x;
		}
	}
	return z;
}

/**
* Updates columns `j..j+3` of the stored triangle of `C` (off the diagonal) over one strip of `K` in the reference's column order, skipping a pair `A(jj,l) = B(jj,l) = 0` as the reference does (`W` holds the strip's `TEMP1` and `TEMP2`).
*
* ## Notes
*
* -   Column `jj` takes rows `0..jj-1` (upper) or `jj+1..N-1` (lower): the tiles, the diagonal-straddling fringe and,
*     lower, the remainder rows of the block.
*
* @private
* @param {boolean} up - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} j - first column of the block
* @param {NonNegativeInteger} l0 - first column of `A` and `B` in the strip
* @param {NonNegativeInteger} kl - strip length
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
*/
function skipStrip( up, N, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	let t1;
	let t2;
	let i0;
	let i1;
	let pa;
	let pb;
	let pc;
	let c;
	let i;
	let m;

	for ( c = 0; c < 4; c++ ) {
		i0 = ( up ) ? 0 : j + c + 1;
		i1 = ( up ) ? j + c : N;
		for ( m = 0; m < kl; m++ ) {
			if ( A[ offsetA + ( ( j + c ) * ar ) + ( ( l0 + m ) * ak ) ] !== 0.0 || B[ offsetB + ( ( j + c ) * br ) + ( ( l0 + m ) * bk ) ] !== 0.0 ) {
				t1 = W[ ( 8 * m ) + ( 2 * c ) ];
				t2 = W[ ( 8 * m ) + ( 2 * c ) + 1 ];
				pa = offsetA + ( i0 * ar ) + ( ( l0 + m ) * ak );
				pb = offsetB + ( i0 * br ) + ( ( l0 + m ) * bk );
				pc = offsetC + ( i0 * sc1 ) + ( ( j + c ) * sc2 );
				for ( i = i0; i < i1; i++ ) {
					C[ pc ] = ( C[ pc ] + ( A[ pa ] * t1 ) ) + ( B[ pb ] * t2 );
					pa += ar;
					pb += br;
					pc += sc1;
				}
			}
		}
	}
}

/**
* Updates the six off-diagonal elements of the 4×4 diagonal block at `(j,j)` of the stored triangle of `C` over one strip of `K` in the reference's per-element order (`W` holds the strip's `TEMP1` and `TEMP2`).
*
* @private
* @param {boolean} up - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} j - first row and column of the block
* @param {NonNegativeInteger} l0 - first column of `A` and `B` in the strip
* @param {NonNegativeInteger} kl - strip length
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
*/
function diagBlock( up, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	let x0, x1, x2, x3, x4, x5, a0, a1, a2, b0, b1, b2, t1, t2, pa, pb, pw, m;

	// Rows r0 < r1 < r2 of the block's three-row strip: 0..2 (upper) or 1..3 (lower)...
	const r = ( up ) ? 0 : 1;
	const pc = offsetC + ( j * sc1 ) + ( j * sc2 );

	// Upper: x0..x5 = C(0,1), C(0,2), C(1,2), C(0,3), C(1,3), C(2,3). Lower: C(1,0), C(2,0), C(3,0), C(2,1), C(3,1), C(3,2)...
	if ( up ) {
		x0 = C[ pc + sc2 ]; x1 = C[ pc + ( 2 * sc2 ) ]; x2 = C[ pc + sc1 + ( 2 * sc2 ) ];
		x3 = C[ pc + ( 3 * sc2 ) ]; x4 = C[ pc + sc1 + ( 3 * sc2 ) ]; x5 = C[ pc + ( 2 * sc1 ) + ( 3 * sc2 ) ];
	} else {
		x0 = C[ pc + sc1 ]; x1 = C[ pc + ( 2 * sc1 ) ]; x2 = C[ pc + ( 3 * sc1 ) ];
		x3 = C[ pc + ( 2 * sc1 ) + sc2 ]; x4 = C[ pc + ( 3 * sc1 ) + sc2 ]; x5 = C[ pc + ( 3 * sc1 ) + ( 2 * sc2 ) ];
	}
	pa = offsetA + ( ( j + r ) * ar ) + ( l0 * ak );
	pb = offsetB + ( ( j + r ) * br ) + ( l0 * bk );
	for ( m = 0; m < kl; m++ ) {
		a0 = A[ pa ]; a1 = A[ pa + ar ]; a2 = A[ pa + ( 2 * ar ) ];
		b0 = B[ pb ]; b1 = B[ pb + br ]; b2 = B[ pb + ( 2 * br ) ];
		pw = 8 * m;
		if ( up ) {
			t1 = W[ pw + 2 ]; t2 = W[ pw + 3 ];
			x0 = ( x0 + ( a0 * t1 ) ) + ( b0 * t2 );
			t1 = W[ pw + 4 ]; t2 = W[ pw + 5 ];
			x1 = ( x1 + ( a0 * t1 ) ) + ( b0 * t2 ); x2 = ( x2 + ( a1 * t1 ) ) + ( b1 * t2 );
			t1 = W[ pw + 6 ]; t2 = W[ pw + 7 ];
			x3 = ( x3 + ( a0 * t1 ) ) + ( b0 * t2 ); x4 = ( x4 + ( a1 * t1 ) ) + ( b1 * t2 ); x5 = ( x5 + ( a2 * t1 ) ) + ( b2 * t2 );
		} else {
			t1 = W[ pw ]; t2 = W[ pw + 1 ];
			x0 = ( x0 + ( a0 * t1 ) ) + ( b0 * t2 ); x1 = ( x1 + ( a1 * t1 ) ) + ( b1 * t2 ); x2 = ( x2 + ( a2 * t1 ) ) + ( b2 * t2 );
			t1 = W[ pw + 2 ]; t2 = W[ pw + 3 ];
			x3 = ( x3 + ( a1 * t1 ) ) + ( b1 * t2 ); x4 = ( x4 + ( a2 * t1 ) ) + ( b2 * t2 );
			t1 = W[ pw + 4 ]; t2 = W[ pw + 5 ];
			x5 = ( x5 + ( a2 * t1 ) ) + ( b2 * t2 );
		}
		pa += ak;
		pb += bk;
	}
	if ( up ) {
		C[ pc + sc2 ] = x0; C[ pc + ( 2 * sc2 ) ] = x1; C[ pc + sc1 + ( 2 * sc2 ) ] = x2;
		C[ pc + ( 3 * sc2 ) ] = x3; C[ pc + sc1 + ( 3 * sc2 ) ] = x4; C[ pc + ( 2 * sc1 ) + ( 3 * sc2 ) ] = x5;
	} else {
		C[ pc + sc1 ] = x0; C[ pc + ( 2 * sc1 ) ] = x1; C[ pc + ( 3 * sc1 ) ] = x2;
		C[ pc + ( 2 * sc1 ) + sc2 ] = x3; C[ pc + ( 3 * sc1 ) + sc2 ] = x4; C[ pc + ( 3 * sc1 ) + ( 2 * sc2 ) ] = x5;
	}
}

/**
* Updates rows `i0..N-1` (fewer than four) of columns `j..j+3` of `C` over one strip of `K` in the reference's per-element order (`W` holds the strip's `TEMP1` and `TEMP2`).
*
* @private
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} N - one past the last row
* @param {NonNegativeInteger} j - first column of the block
* @param {NonNegativeInteger} l0 - first column of `A` and `B` in the strip
* @param {NonNegativeInteger} kl - strip length
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
*/
function rows( i0, N, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	let x0, x1, x2, x3, a, b, pa, pb, pc, pw, i, m;

	for ( i = i0; i < N; i++ ) {
		pc = offsetC + ( i * sc1 ) + ( j * sc2 );
		x0 = C[ pc ]; x1 = C[ pc + sc2 ]; x2 = C[ pc + ( 2 * sc2 ) ]; x3 = C[ pc + ( 3 * sc2 ) ];
		pa = offsetA + ( i * ar ) + ( l0 * ak );
		pb = offsetB + ( i * br ) + ( l0 * bk );
		for ( m = 0; m < kl; m++ ) {
			a = A[ pa ];
			b = B[ pb ];
			pw = 8 * m;
			x0 = ( x0 + ( a * W[ pw ] ) ) + ( b * W[ pw + 1 ] );
			x1 = ( x1 + ( a * W[ pw + 2 ] ) ) + ( b * W[ pw + 3 ] );
			x2 = ( x2 + ( a * W[ pw + 4 ] ) ) + ( b * W[ pw + 5 ] );
			x3 = ( x3 + ( a * W[ pw + 6 ] ) ) + ( b * W[ pw + 7 ] );
			pa += ak;
			pb += bk;
		}
		C[ pc ] = x0; C[ pc + sc2 ] = x1; C[ pc + ( 2 * sc2 ) ] = x2; C[ pc + ( 3 * sc2 ) ] = x3;
	}
}

/**
* Updates one element `C(ii,jj)` in the reference's order: `C(ii,jj) = (C(ii,jj) + A(ii,l)*(alpha*B(jj,l))) + B(ii,l)*(alpha*A(jj,l))` for `l = 0..K-1`, skipping a pair `A(jj,l) = B(jj,l) = 0`.
*
* ## Notes
*
* -   With finite values the skip changes only the sign of a zero (`-0 + +0` is `+0`), so the loop tests for a zero
*     pair only when `A` and `B` hold one (`skip`).
*
* @private
* @param {NonNegativeInteger} ii - row index
* @param {NonNegativeInteger} jj - column index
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
* @param {Float64Array} C - input/output matrix
* @param {NonNegativeInteger} q - index of `C(ii,jj)`
* @param {boolean} skip - boolean indicating whether `A` and `B` may hold a zero pair
*/
function cell( ii, jj, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, q, skip ) {
	let x;
	let y;
	let c;
	let l;

	const pai = offsetA + ( ii * ar );
	const pbi = offsetB + ( ii * br );
	const paj = offsetA + ( jj * ar );
	const pbj = offsetB + ( jj * br );
	c = C[ q ];
	for ( l = 0; l < K; l++ ) {
		x = A[ paj + ( l * ak ) ];
		y = B[ pbj + ( l * bk ) ];
		if ( !skip || x !== 0.0 || y !== 0.0 ) {
			c = ( c + ( A[ pai + ( l * ak ) ] * ( alpha * y ) ) ) + ( B[ pbi + ( l * bk ) ] * ( alpha * x ) );
		}
	}
	C[ q ] = c;
}

/**
* Updates the remainder columns `nb..N-1` of the stored triangle of `C` element by element in the reference's order (see `cell`).
*
* @private
* @param {boolean} up - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} nb - first remainder column
* @param {NonNegativeInteger} N - order of matrix `C`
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
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @param {boolean} skip - boolean indicating whether `A` and `B` may hold a zero pair
* @returns {Float64Array} `C`
*/
function remainder( up, nb, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, skip ) {
	let i0;
	let i1;
	let ii;
	let jj;

	for ( jj = nb; jj < N; jj++ ) {
		i0 = ( up ) ? 0 : jj + 1;
		i1 = ( up ) ? jj : N;
		for ( ii = i0; ii < i1; ii++ ) {
			cell( ii, jj, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, offsetC + ( ii * sc1 ) + ( jj * sc2 ), skip );
		}
	}
	return C;
}

/**
* Updates the full 4×4 tiles in rows `i0..i1-1` (a multiple of 4 rows) of columns `j..j+3` of `C` over one strip of `K` in the reference's per-element order, with the strip's `TEMP1` and `TEMP2` in `W`.
*
* ## Notes
*
* -   Each accumulator starts from `C` and takes `(c + A(i,l)*TEMP1) + B(i,l)*TEMP2` for `l` in turn, as the reference.
* -   A function of its own, called once per block and strip, so V8 optimizes it as a whole rather than entering it
*     on the stack partway through a call.
*
* @private
* @param {NonNegativeInteger} i0 - first row
* @param {NonNegativeInteger} i1 - one past the last row
* @param {NonNegativeInteger} j - first column of the block
* @param {NonNegativeInteger} l0 - first column of `A` and `B` in the strip
* @param {NonNegativeInteger} kl - strip length
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
*/
function tiles( i0, i1, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	// 16 register accumulators declared first (V8 register allocation is sensitive to declaration order; see bench/dgemm-opt/reports/)...
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, pcc, pak, pbk, a0;
	let a1, a2, a3, b0, b1, b2, b3, t1, t2, pc, pw, i, l;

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
		pb0 = offsetB + ( i * br ) + ( l0 * bk );
		pb1 = pb0 + br;
		pb2 = pb1 + br;
		pb3 = pb2 + br;

		for ( l = 0; l < kl; l++ ) {
			pak = l * ak;
			pbk = l * bk;
			pw = l * 8;
			a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
			b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
			t1 = W[ pw ]; t2 = W[ pw + 1 ];
			c00 = ( c00 + ( a0 * t1 ) ) + ( b0 * t2 ); c10 = ( c10 + ( a1 * t1 ) ) + ( b1 * t2 ); c20 = ( c20 + ( a2 * t1 ) ) + ( b2 * t2 ); c30 = ( c30 + ( a3 * t1 ) ) + ( b3 * t2 );
			t1 = W[ pw + 2 ]; t2 = W[ pw + 3 ];
			c01 = ( c01 + ( a0 * t1 ) ) + ( b0 * t2 ); c11 = ( c11 + ( a1 * t1 ) ) + ( b1 * t2 ); c21 = ( c21 + ( a2 * t1 ) ) + ( b2 * t2 ); c31 = ( c31 + ( a3 * t1 ) ) + ( b3 * t2 );
			t1 = W[ pw + 4 ]; t2 = W[ pw + 5 ];
			c02 = ( c02 + ( a0 * t1 ) ) + ( b0 * t2 ); c12 = ( c12 + ( a1 * t1 ) ) + ( b1 * t2 ); c22 = ( c22 + ( a2 * t1 ) ) + ( b2 * t2 ); c32 = ( c32 + ( a3 * t1 ) ) + ( b3 * t2 );
			t1 = W[ pw + 6 ]; t2 = W[ pw + 7 ];
			c03 = ( c03 + ( a0 * t1 ) ) + ( b0 * t2 ); c13 = ( c13 + ( a1 * t1 ) ) + ( b1 * t2 ); c23 = ( c23 + ( a2 * t1 ) ) + ( b2 * t2 ); c33 = ( c33 + ( a3 * t1 ) ) + ( b3 * t2 );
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

/**
* Updates the diagonal of `C` in the reference's order, `C(j,j) = (C(j,j) + A(j,l)*(alpha*B(j,l))) + B(j,l)*(alpha*A(j,l))` for `l = 0..K-1`, skipping a pair `A(j,l) = B(j,l) = 0`.
*
* ## Notes
*
* -   Four diagonal elements at a time (four independent chains of adds). A group of rows in which `A` holds a zero is
*     summed again with the skip, which can keep the sign of a zero.
*
* @private
* @param {NonNegativeInteger} N - order of matrix `C`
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
* @param {Float64Array} C - input/output matrix
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @returns {integer} flags: 1 if `A` and `B` hold a zero pair, plus 2 if a diagonal element is not finite
*/
function diagonal( N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	let d0, d1, d2, d3, x0, x1, x2, x3, y0, y1, y2, y3, chk, rz, hz, pa, pb, j0, j1, jj, l, p, q;

	const sd = sc1 + sc2;
	chk = 0.0;
	hz = false;
	for ( j0 = 0; j0 < N; j0 += 4 ) {
		rz = true;
		if ( j0 + 4 <= N ) {
			pa = offsetA + ( j0 * ar );
			pb = offsetB + ( j0 * br );
			p = offsetC + ( j0 * sd );
			d0 = C[ p ]; d1 = C[ p + sd ]; d2 = C[ p + ( 2 * sd ) ]; d3 = C[ p + ( 3 * sd ) ];
			rz = false;
			for ( l = 0; l < K; l++ ) {
				x0 = A[ pa ]; x1 = A[ pa + ar ]; x2 = A[ pa + ( 2 * ar ) ]; x3 = A[ pa + ( 3 * ar ) ];
				y0 = B[ pb ]; y1 = B[ pb + br ]; y2 = B[ pb + ( 2 * br ) ]; y3 = B[ pb + ( 3 * br ) ];
				if ( x0 === 0.0 || x1 === 0.0 || x2 === 0.0 || x3 === 0.0 ) {
					rz = true;
				}
				d0 = ( d0 + ( x0 * ( alpha * y0 ) ) ) + ( y0 * ( alpha * x0 ) );
				d1 = ( d1 + ( x1 * ( alpha * y1 ) ) ) + ( y1 * ( alpha * x1 ) );
				d2 = ( d2 + ( x2 * ( alpha * y2 ) ) ) + ( y2 * ( alpha * x2 ) );
				d3 = ( d3 + ( x3 * ( alpha * y3 ) ) ) + ( y3 * ( alpha * x3 ) );
				pa += ak;
				pb += bk;
			}
			if ( !rz ) {
				C[ p ] = d0; C[ p + sd ] = d1; C[ p + ( 2 * sd ) ] = d2; C[ p + ( 3 * sd ) ] = d3;
				chk += ( d0 + d1 + d2 + d3 ) * 0.0;
			}
		}
		if ( rz ) {
			// A zero in these rows (or fewer than four left): one element at a time, with the reference's skip...
			j1 = ( j0 + 4 <= N ) ? j0 + 4 : N;
			for ( jj = j0; jj < j1; jj++ ) {
				pa = offsetA + ( jj * ar );
				pb = offsetB + ( jj * br );
				q = offsetC + ( jj * sd );
				d0 = C[ q ];
				for ( l = 0; l < K; l++ ) {
					x0 = A[ pa + ( l * ak ) ];
					y0 = B[ pb + ( l * bk ) ];
					if ( x0 === 0.0 && y0 === 0.0 ) {
						hz = true;
					} else {
						d0 = ( d0 + ( x0 * ( alpha * y0 ) ) ) + ( y0 * ( alpha * x0 ) );
					}
				}
				C[ q ] = d0;
				chk += d0 * 0.0;
			}
		}
	}
	return ( ( hz ) ? 1 : 0 ) + ( ( chk === 0.0 ) ? 0 : 2 );
}

/**
* Accumulates `C(triangle) += alpha*A*B^T + alpha*B*A^T` (no-transpose, finite `alpha`) in the reference's per-element order with 4×4 register tiles.
*
* ## Notes
*
* -   Beta has already been applied. The reference updates column `J` of `C` as
*     `C(I,J) = C(I,J) + A(I,L)*TEMP1 + B(I,L)*TEMP2` (left to right) with `TEMP1 = ALPHA*B(J,L)` and
*     `TEMP2 = ALPHA*A(J,L)`, for `L = 1..K` in turn, skipping a pair `A(J,L) = B(J,L) = 0`. Each tile keeps that
*     order: its accumulators start from `C`, and the column factors come from `W`, filled once per 4-column block
*     and strip of `K` (a strip boundary stores and reloads the accumulators, which changes no bits). A block whose
*     strip holds a zero pair runs that strip in the reference's column order with the skip instead; the
*     diagonal-straddling fringe and the remainders use scalar loops with the skip.
* -   The diagonal comes first; it also notes whether `A` and `B` hold a zero pair (`hz`: only then do the scalar
*     cells test for one). A non-finite result flags a row of `A` or `B` that is not finite (or an overflow), and then
*     the off-diagonal part runs in `reference()`, whose skips keep an infinity or NaN out of `C` the way the
*     reference does (ticket 0156).
*
* @private
* @param {boolean} up - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A` and `B`
* @param {number} alpha - scalar multiplier (finite)
* @param {Float64Array} A - first input matrix (N-by-K)
* @param {integer} ar - stride of the first dimension of `A`
* @param {integer} ak - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - index offset for `A`
* @param {Float64Array} B - second input matrix (N-by-K)
* @param {integer} br - stride of the first dimension of `B`
* @param {integer} bk - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - index offset for `B`
* @param {Float64Array} C - input/output symmetric matrix (only the stored triangle is accessed)
* @param {integer} sc1 - stride of the first dimension of `C`
* @param {integer} sc2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - index offset for `C`
* @returns {Float64Array} `C`
*/
function axpy2( up, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC ) {
	let kl, l0, i0, i1, f, j;

	// The diagonal first, in the reference order with its skip...
	f = diagonal( N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
	const hz = ( ( f & 1 ) !== 0 ); // eslint-disable-line no-bitwise
	if ( f > 1 ) {
		// Not finite: the off-diagonal part in the reference order, with its skips...
		return reference( up, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, false );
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
		for ( l0 = 0; l0 < K; l0 += KB ) {
			kl = ( K - l0 < KB ) ? K - l0 : KB;
			if ( fill( alpha, A, ar, ak, offsetA + ( j * ar ) + ( l0 * ak ), B, br, bk, offsetB + ( j * br ) + ( l0 * bk ), kl ) ) {
				// The strip holds a zero pair A(j+c,l) = B(j+c,l) = 0: the reference's column order with its skip...
				skipStrip( up, N, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
				continue;
			}
			if ( i1 > i0 ) {
				tiles( i0, i1, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
			}
			diagBlock( up, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
			if ( !up && i1 < N ) {
				rows( i1, N, j, l0, kl, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
			}
		}
	}

	// Remainder columns nb..N-1 (scalar, exact triangle bounds)...
	return remainder( up, nb, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC, hz );
}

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
function tiled( upper, N, K, alpha, X, strideX1, strideX2, offsetX, Y, strideY1, strideY2, offsetY, C, strideC1, strideC2, offsetC ) {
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
				py = offsetY + ( jj * yr );
				for ( ii = i; ii < jj; ii++ ) {
					tt = 0.0;
					px = offsetX + ( ii * xr );
					for ( l = 0; l < K; l++ ) {
						tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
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
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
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
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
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
			py = offsetY + ( jj * yr );
			for ( ii = i; ii < N; ii++ ) {
				tt = 0.0;
				px = offsetX + ( ii * xr );
				for ( l = 0; l < K; l++ ) {
					tt += X[ px + ( l * xk ) ] * Y[ py + ( l * yk ) ];
				}
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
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
			C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] += alpha * tt;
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
* -   4×4 register-tiled kernel over the stored triangle (dgemm pattern; see
*     lib/blas/dgemm/lib/base.js and bench/dgemm-opt/). Beta scaling is
*     applied to the triangle first (reference order).
* -   Every element is formed in the reference's order, so results match
*     reference BLAS bit for bit. No-transpose (`axpy2`) adds
*     `A(i,l)*(alpha*B(j,l))` and then `B(i,l)*(alpha*A(j,l))` into C for each
*     `l` in turn, both products fused in one tile pass. Transpose forms
*     `alpha*TEMP1` and `alpha*TEMP2` from dot products summed from zero, in two
*     sequential tiled passes (`C += alpha*op(A)*op(B)^T`, then
*     `C += alpha*op(B)*op(A)^T`); the second pass is the first with `A` and `B`
*     swapped, so one private helper (`tiled`) covers both.
* -   General-stride formulation: effective strides (`ar`, `ak`) and (`br`,
*     `bk`) derived from the transpose flag cover both trans modes and both
*     layouts with one kernel.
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
	let pa, pb, ic, z0, t, i, j, l;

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
	if ( alpha === 0.0 ) {
		return C;
	}

	if ( nota ) {
		if ( K === 0 ) {
			return C;
		}
		// The reference skips the update of column j when A(j,l) = B(j,l) = 0, so a non-finite alpha does not reach C through a zero pair (ticket 0156)...
		if ( alpha - alpha !== 0.0 ) {
			return reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, sc1, sc2, offsetC, true );
		}
		return axpy2( upper, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
	}

	// Transpose: each C(i,j) gets (C(i,j) + alpha*TEMP1) + alpha*TEMP2, TEMP1 and TEMP2 summed from zero in l order, as in the reference (with K = 0 too: alpha*0 is formed). The diagonal first, where TEMP1 = TEMP2...
	for ( j = 0; j < N; j++ ) {
		pa = offsetA + ( j * ar );
		pb = offsetB + ( j * br );
		t = 0.0;
		for ( l = 0; l < K; l++ ) {
			t += A[ pa + ( l * ak ) ] * B[ pb + ( l * bk ) ];
		}
		ic = offsetC + ( j * sc1 ) + ( j * sc2 );
		C[ ic ] += alpha * t;
		C[ ic ] += alpha * t;
	}

	// C(triangle) += alpha*op(A)*op(B)^T, then C(triangle) += alpha*op(B)*op(A)^T (off the diagonal)...
	tiled( upper, N, K, alpha, A, ar, ak, offsetA, B, br, bk, offsetB, C, sc1, sc2, offsetC );
	tiled( upper, N, K, alpha, B, br, bk, offsetB, A, ar, ak, offsetA, C, sc1, sc2, offsetC );
	return C;
}


// EXPORTS //

export default dsyr2k;
