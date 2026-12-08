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
* PROTO (ticket 0133): C(triangle) += alpha*A*A^T for trans = 'no-transpose' in the reference's per-element order.
* Beta has already been applied. Each C(i,j) is the running accumulator: C(i,j) = C(i,j) + (alpha*A(j,l))*A(i,l), l = 0..K-1.
* The 4x4 register tile keeps that order: its accumulators start from C, and the column factor alpha*A(j,l) is formed per l.
*/
function axpy( up, N, K, alpha, A, sa1, sa2, offsetA, C, sc1, sc2, offsetC ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, pa0, pa1, pa2, pa3, pb0, pb1, pb2, pb3, pcc, pak, a0, a1, a2;
	let a3, b0, b1, b2, b3, pc, jj, ii, pa, pb, tt, chk, i, j, l, p, pw;

	if ( alpha - alpha !== 0.0 ) {
		return reference( up, N, K, alpha, A, sa1, sa2, offsetA, C, sc1, sc2, offsetC, true );
	}
	const ar = sa1;
	const ak = sa2;

	// Diagonal first, in the reference order; a non-finite result flags a row of A that is not finite (ticket 0156)...
	chk = 0.0;
	for ( jj = 0; jj < N; jj++ ) {
		pa = offsetA + ( jj * ar );
		p = offsetC + ( jj * sc1 ) + ( jj * sc2 );
		tt = C[ p ];
		for ( l = 0; l < K; l++ ) {
			a0 = A[ pa + ( l * ak ) ];
			tt += ( alpha * a0 ) * a0;
		}
		C[ p ] = tt;
		chk += tt * 0.0;
	}
	if ( chk !== 0.0 ) {
		return reference( up, N, K, alpha, A, sa1, sa2, offsetA, C, sc1, sc2, offsetC, false );
	}

	if ( SCRATCH.length < 4 * K ) {
		SCRATCH = new Float64Array( 4 * K );
	}
	const W = SCRATCH; // alpha*A(j:j+3,l) for the current column block (same values the reference's TEMP takes)
	const nb = N - ( N % 4 );
	if ( up ) {
		for ( j = 0; j < nb; j += 4 ) {
			pb0 = offsetA + ( j * ar );
			pb1 = pb0 + ar;
			pb2 = pb1 + ar;
			pb3 = pb2 + ar;
			fill( pb0 );
			for ( i = 0; i + 4 <= j; i += 4 ) {
				pc = offsetC + ( i * sc1 ) + ( j * sc2 );
				pcc = pc;
				c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
				pcc = pc + sc2;
				c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
				pcc = pc + (2*sc2);
				c02=C[pcc]; c12=C[pcc+sc1]; c22=C[pcc+(2*sc1)]; c32=C[pcc+(3*sc1)];
				pcc = pc + (3*sc2);
				c03=C[pcc]; c13=C[pcc+sc1]; c23=C[pcc+(2*sc1)]; c33=C[pcc+(3*sc1)];
				pa0 = offsetA + ( i * ar );
				pa1 = pa0 + ar;
				pa2 = pa1 + ar;
				pa3 = pa2 + ar;
				for ( l = 0; l < K; l++ ) {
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
			for ( jj = j; jj < j + 4; jj++ ) {
				for ( ii = i; ii < jj; ii++ ) {
					cell( ii, jj );
				}
			}
		}
		for ( jj = nb; jj < N; jj++ ) {
			for ( ii = 0; ii < jj; ii++ ) {
				cell( ii, jj );
			}
		}
		return C;
	}
	for ( j = 0; j < nb; j += 4 ) {
		pb0 = offsetA + ( j * ar );
		pb1 = pb0 + ar;
		pb2 = pb1 + ar;
		pb3 = pb2 + ar;
		fill( pb0 );
		for ( jj = j; jj < j + 4; jj++ ) {
			for ( ii = jj + 1; ii < j + 4; ii++ ) {
				cell( ii, jj );
			}
		}
		for ( i = j + 4; i + 4 <= N; i += 4 ) {
			pc = offsetC + ( i * sc1 ) + ( j * sc2 );
			pcc = pc;
			c00=C[pcc]; c10=C[pcc+sc1]; c20=C[pcc+(2*sc1)]; c30=C[pcc+(3*sc1)];
			pcc = pc + sc2;
			c01=C[pcc]; c11=C[pcc+sc1]; c21=C[pcc+(2*sc1)]; c31=C[pcc+(3*sc1)];
			pcc = pc + (2*sc2);
			c02=C[pcc]; c12=C[pcc+sc1]; c22=C[pcc+(2*sc1)]; c32=C[pcc+(3*sc1)];
			pcc = pc + (3*sc2);
			c03=C[pcc]; c13=C[pcc+sc1]; c23=C[pcc+(2*sc1)]; c33=C[pcc+(3*sc1)];
			pa0 = offsetA + ( i * ar );
			pa1 = pa0 + ar;
			pa2 = pa1 + ar;
			pa3 = pa2 + ar;
			for ( l = 0; l < K; l++ ) {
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
		for ( jj = j; jj < j + 4; jj++ ) {
			for ( ii = i; ii < N; ii++ ) {
				cell( ii, jj );
			}
		}
	}
	for ( jj = nb; jj < N; jj++ ) {
		for ( ii = jj + 1; ii < N; ii++ ) {
			cell( ii, jj );
		}
	}
	return C;

	// Fill W with alpha*A(j+c,l), c = 0..3...
	function fill( q ) {
		for ( let m = 0; m < K; m++ ) {
			const r = q + ( m * ak );
			W[ 4 * m ] = alpha * A[ r ];
			W[ ( 4 * m ) + 1 ] = alpha * A[ r + ar ];
			W[ ( 4 * m ) + 2 ] = alpha * A[ r + ( 2 * ar ) ];
			W[ ( 4 * m ) + 3 ] = alpha * A[ r + ( 3 * ar ) ];
		}
	}

	// Scalar cell in the reference order.
	function cell( ii, jj ) {
		const pi = offsetA + ( ii * ar );
		const pj = offsetA + ( jj * ar );
		const q = offsetC + ( ii * sc1 ) + ( jj * sc2 );
		let c = C[ q ];
		for ( let m = 0; m < K; m++ ) {
			c += ( alpha * A[ pj + ( m * ak ) ] ) * A[ pi + ( m * ak ) ];
		}
		C[ q ] = c;
	}
}


// Module-level workspace for the per-column-block temps (grown on demand; avoids a per-call allocation)...
let SCRATCH = new Float64Array( 1024 );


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
*     remainders use reference-style scalar loops with exact triangle bounds.
* -   General-stride formulation: effective strides (ar, ak) derived from the
*     transpose flag cover both trans modes and both layouts with one kernel.
*     C(i,j) += op(A)(i,:)·op(A)(j,:) — row i and row j of op(A) are addressed
*     through the same effective strides, exactly like dgemm's op(A)/op(B).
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
	let a3, b0, b1, b2, b3, pc, ic, jj, ii, pa, pb, tt, i, j, l;

	const up = ( uplo === 'upper' );
	const nt = ( trans === 'no-transpose' );
	let ovw;

	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const sc1 = strideC1;
	const sc2 = strideC2;

	// Effective strides: op(A) is N×K and op(A)(i,l) = A[ offsetA + (i*ar) + (l*ak) ]
	const ar = ( nt ) ? strideA1 : strideA2;
	const ak = ( nt ) ? strideA2 : strideA1;

	// Apply beta to the stored triangle first (reference behavior)...
	if ( beta !== 1.0 && !( !nt && beta === 0.0 && alpha !== 0.0 ) ) {
		if ( up ) {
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
	// Transpose with K = 0 still forms C = alpha*0 (+ beta*C), as the reference does...
	if ( alpha === 0.0 || ( nt && K === 0 ) ) {
		return C;
	}
	ovw = ( !nt && beta === 0.0 ); // transpose, beta = 0: C = alpha*temp (reference), not 0 + alpha*temp

	// The reference (no-transpose) skips the update of column j when A(j,l) = 0; that changes a value only when A or alpha is not finite (ticket 0156)...
	if ( nt && alpha - alpha !== 0.0 ) {
		return reference( up, N, K, alpha, A, strideA1, strideA2, offsetA, C, sc1, sc2, offsetC, true );
	}

	// PROTO (ticket 0133): no-transpose runs the reference's axpy order: C(i,j) = beta*C(i,j), then C(i,j) += (alpha*A(j,l))*A(i,l) for l = 0..K-1...
	if ( nt ) {
		return axpy( up, N, K, alpha, A, strideA1, strideA2, offsetA, C, sc1, sc2, offsetC );
	}

	// The diagonal first: C(j,j) += alpha * op(A)(j,:)·op(A)(j,:), the fringe's own formula. A sum of squares is not finite exactly when its row of op(A) holds an infinity or NaN (or it overflows), so this also detects, at no extra cost, the A for which the reference's skips matter...
	tt = 0.0;
	for ( jj = 0; jj < N; jj++ ) {
		pa = offsetA + ( jj * ar );
		a0 = 0.0;
		for ( l = 0; l < K; l++ ) {
			a0 += A[ pa + ( l * ak ) ] * A[ pa + ( l * ak ) ];
		}
		C[ offsetC + ( jj * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * a0 : C[ offsetC + ( jj * sc1 ) + ( jj * sc2 ) ] + ( alpha * a0 );
		tt += a0 * 0.0;
	}
	if ( nt && tt !== 0.0 ) {
		// Not finite: the off-diagonal part in the reference order, with its skips...
		return reference( up, N, K, alpha, A, strideA1, strideA2, offsetA, C, sc1, sc2, offsetC, false );
	}

	// Accumulate C(triangle) += alpha * op(A) * op(A)^T with 4×4 register tiles...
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
				pb = offsetA + ( jj * ar );
				for ( ii = i; ii < jj; ii++ ) {
					tt = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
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
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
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
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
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
				pb = offsetA + ( jj * ar );
				for ( ii = i; ii < N; ii++ ) {
					tt = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						tt += A[ pa + ( l * ak ) ] * A[ pb + ( l * ak ) ];
					}
					C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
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
				C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] = ( ovw ) ? alpha * tt : C[ offsetC + ( ii * sc1 ) + ( jj * sc2 ) ] + ( alpha * tt );
			}
		}
	}
	return C;
}


// EXPORTS //

export default dsyrk;
