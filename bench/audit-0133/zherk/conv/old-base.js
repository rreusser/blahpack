/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines-per-function, max-params, max-statements, max-depth */

// MODULES //

import { reinterpret } from '../../../../lib/util.js';
import mixed from '../../../../lib/mixed.js';


// FUNCTIONS //

/**
* Computes `C(triangle) := alpha*A*A^H + beta*C` (no-transpose) in the reference order, with the reference's skip of a zero `A(j,l)`.
*
* ## Notes
*
* -   The reference forms `TEMP = ALPHA*DCONJG(A(J,L))` and updates column `J` of `C` only when `A(J,L)` is nonzero, so
*     an infinity or NaN in `A(I,L)` (or in `alpha`) does not reach `C(I,J)` through a zero `A(J,L)`. `zherk` runs this
*     path when `alpha` or a row of `A` is not finite; with finite values the skip changes no value (only the sign of a
*     zero), and the register-tiled kernel runs.
* -   Diagonal cells `C(j,j)` with `j < j0` are left alone (the caller has already computed them). From row `j0` on,
*     the diagonal is `DBLE(C(j,j)) + DBLE(TEMP*A(j,l))` with an imaginary part of zero, as in the reference.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Complex128Array} A - complex input matrix (N-by-K)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for `A` (in complex elements)
* @param {number} beta - real scalar multiplier
* @param {Complex128Array} C - input/output Hermitian matrix (only the stored triangle is accessed)
* @param {integer} strideC1 - stride of the first dimension of `C` (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of `C` (in complex elements)
* @param {NonNegativeInteger} offsetC - index offset for `C` (in complex elements)
* @param {NonNegativeInteger} j0 - first row whose diagonal cell this path computes
*/
function reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC, j0 ) {
	const Av = reinterpret( A, 0 );
	const Cv = reinterpret( C, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const oC = offsetC * 2;
	let ajR;
	let ajI;
	let tR;
	let tI;
	let aR;
	let aI;
	let i0;
	let i1;
	let pc;
	let pa;
	let x;
	let y;
	let i;
	let j;
	let l;

	for ( j = 0; j < N; j++ ) {
		i0 = ( upper ) ? 0 : j;
		i1 = ( upper ) ? j + 1 : N;

		// Beta pass over column j of the triangle...
		pc = oC + ( i0 * sc1 ) + ( j * sc2 );
		for ( i = i0; i < i1; i++ ) {
			if ( i === j ) {
				if ( j >= j0 ) {
					Cv[ pc ] = ( beta === 0.0 ) ? 0.0 : beta * Cv[ pc ];
					Cv[ pc + 1 ] = 0.0;
				}
			} else if ( beta === 0.0 ) {
				Cv[ pc ] = 0.0;
				Cv[ pc + 1 ] = 0.0;
			} else if ( beta !== 1.0 ) {
				x = Cv[ pc ];
				y = Cv[ pc + 1 ];
				Cv[ pc ] = mixed.rmulRe( beta, x, y );
				Cv[ pc + 1 ] = mixed.rmulIm( beta, x, y );
			}
			pc += sc1;
		}

		// Rank-1 updates, skipping a zero A(j,l)...
		for ( l = 0; l < K; l++ ) {
			pa = oA + ( j * sa1 ) + ( l * sa2 );
			ajR = Av[ pa ];
			ajI = -Av[ pa + 1 ];
			if ( ajR !== 0.0 || ajI !== 0.0 ) {
				tR = mixed.rmulRe( alpha, ajR, ajI );
				tI = mixed.rmulIm( alpha, ajR, ajI );
				pc = oC + ( i0 * sc1 ) + ( j * sc2 );
				pa = oA + ( i0 * sa1 ) + ( l * sa2 );
				for ( i = i0; i < i1; i++ ) {
					aR = Av[ pa ];
					aI = Av[ pa + 1 ];
					if ( i !== j ) {
						Cv[ pc ] += ( tR * aR ) - ( tI * aI );
						Cv[ pc + 1 ] += ( tR * aI ) + ( tI * aR );
					} else if ( j >= j0 ) {
						Cv[ pc ] += ( tR * aR ) - ( tI * aI );
					}
					pc += sc1;
					pa += sa1;
				}
			}
		}
	}
}


// MAIN //

/**
* Performs one of the Hermitian rank k operations C := α·A·Aᴴ + β·C, or C := α·Aᴴ·A + β·C.
*
* ## Notes
*
* -   2x2 complex register-tiled kernel over the STORED triangle (the settled
*     complex level-3 tile geometry; see bench/zgemm-opt/GEOMETRY.md). Each
*     C(i,j) is accumulated in registers across the whole K loop, so C is
*     touched once and every A load is reused across the tile.
* -   Both trans modes and both layouts collapse into one general-stride path:
*     effective strides (ar, ak) derived from the transpose flag, and the
*     conjugation folds into a hoisted +/-1 sign flag on the imaginary lane
*     (csa on the row operand, csb on the column operand) — never a per-element
*     branch. trans=N: C(i,j)=alpha*sum A(i,l)*conj(A(j,l)); trans=C:
*     C(i,j)=alpha*sum conj(A(l,i))*A(l,j).
* -   Faithful 4-mul/2-add complex product (no Gauss/Karatsuba). alpha/beta are
*     real, so scaling is cheap and applied in one shot (alpha*acc + beta*Cold).
* -   Full 2x2 tiles lie strictly off the diagonal; the diagonal-straddling
*     fringe and remainders use scalar cells. The DIAGONAL is real by
*     construction: diagonal cells accumulate a real sum of squares and store
*     imag = 0, ignoring any stored imaginary part (reference DBLE semantics).
* -   The opposite triangle of C is never read or written.
* -   The diagonal is computed first, in its own pass. For trans=N, a row of A
*     whose sum of squares is not finite (an infinity or NaN), or a non-finite
*     alpha, sends the rest to a reference-order path with the reference's skip
*     of a zero A(j,l) (ticket 0156).
* -   K==0 with trans=C is not a quick return: the reference still stores
*     alpha*0 + beta*C, which the tiled path forms with zero accumulators.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'` for A*A^H, `'conjugate-transpose'` for A^H*A
* @param {NonNegativeInteger} N - order of matrix C
* @param {NonNegativeInteger} K - number of columns of A (if trans = 'no-transpose') or rows (if trans = 'conjugate-transpose')
* @param {number} alpha - real scalar multiplier
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @param {number} beta - real scalar multiplier
* @param {Complex128Array} C - input/output Hermitian matrix (only upper or lower triangle accessed)
* @param {integer} strideC1 - stride of the first dimension of C (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (in complex elements)
* @param {NonNegativeInteger} offsetC - index offset for C (in complex elements)
* @returns {Complex128Array} `C`
*/
function zherk( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC ) {
	// 8 complex-tile accumulator doubles declared first (V8 register allocation
	// is sensitive to declaration order; see bench/dgemm-opt/reports/).
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I, a0R, a0I, a1R, a1I, b0R;
	let b0I, b1R, b1I, pa0, pa1, pb0, pb1, pak, pc, tR, tI;
	/** @type {number} */
	let ar;
	/** @type {number} */
	let ak;
	/** @type {number} */
	let csa;
	/** @type {number} */
	let csb;
	/** @type {number} */
	let sc1;
	/** @type {number} */
	let sc2;
	let i, j, l, ii, ic;
	/** @type {number} */
	let oA;
	/** @type {number} */
	let oC;
	/** @type {Float64Array} */
	let Av;
	/** @type {Float64Array} */
	let Cv;

	const upper = ( uplo === 'upper' );
	const nota = ( trans === 'no-transpose' );

	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	// Float64Array views; offsets/strides in Float64 units.
	Av = reinterpret( A, 0 );
	oA = offsetA * 2;
	Cv = reinterpret( C, 0 );
	oC = offsetC * 2;

	// Effective strides: op(A)(i,l) = A[ oA + (i*ar) + (l*ak) ]. For trans=N,
	// op(A)=A; for trans=C, op(A)(i,l)=A(l,i). csa/csb carry the conjugation.
	ar = ( nota ) ? strideA1 * 2 : strideA2 * 2;
	ak = ( nota ) ? strideA2 * 2 : strideA1 * 2;
	csa = ( nota ) ? 1.0 : -1.0; // conj on row operand
	csb = ( nota ) ? -1.0 : 1.0; // conj on column operand
	sc1 = strideC1 * 2;
	sc2 = strideC2 * 2;

	// No multiply (alpha==0, or K==0 with trans=N; beta!=1): scale the stored
	// triangle by beta, forcing the diagonal real (imag=0). Reference DBLE
	// semantics. With trans=C and K==0 the reference still stores
	// alpha*0 + beta*C (NaN for a non-finite alpha), as the tiled path does.
	if ( alpha === 0.0 || ( K === 0 && nota ) ) {
		if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc2 );
				if ( beta === 0.0 ) {
					for ( i = 0; i <= j; i++ ) {
						Cv[ ic ] = 0.0;
						Cv[ ic + 1 ] = 0.0;
						ic += sc1;
					}
				} else {
					for ( i = 0; i < j; i++ ) {
						tR = Cv[ ic ];
						tI = Cv[ ic + 1 ];
						Cv[ ic ] = mixed.rmulRe( beta, tR, tI );
						Cv[ ic + 1 ] = mixed.rmulIm( beta, tR, tI );
						ic += sc1;
					}
					// Diagonal: scale real part only, imag = 0.
					Cv[ ic ] *= beta;
					Cv[ ic + 1 ] = 0.0;
				}
			}
		} else if ( beta === 0.0 ) {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc1 ) + ( j * sc2 );
				for ( i = j; i < N; i++ ) {
					Cv[ ic ] = 0.0;
					Cv[ ic + 1 ] = 0.0;
					ic += sc1;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc1 ) + ( j * sc2 );
				// Diagonal: scale real part only, imag = 0.
				Cv[ ic ] *= beta;
				Cv[ ic + 1 ] = 0.0;
				ic += sc1;
				for ( i = j + 1; i < N; i++ ) {
					tR = Cv[ ic ];
					tI = Cv[ ic + 1 ];
					Cv[ ic ] = mixed.rmulRe( beta, tR, tI );
					Cv[ ic + 1 ] = mixed.rmulIm( beta, tR, tI );
					ic += sc1;
				}
			}
		}
		return C;
	}

	// The reference (no-transpose) updates column j only when A(j,l) is nonzero; that changes a value only when A or alpha is not finite (ticket 0156)...
	if ( nota && alpha - alpha !== 0.0 ) {
		reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC, 0 );
		return C;
	}

	// The diagonal first (it touches no other cell of C). A sum of squares is not finite exactly when its row of op(A) holds an infinity or NaN (or it overflows), so this also detects, at no extra cost, the A for which the reference's skips matter...
	for ( j = 0; j < N; j++ ) {
		pb0 = oA + ( j * ar );
		tR = 0.0;
		for ( l = 0; l < K; l++ ) {
			pak = pb0 + ( l * ak );
			a0R = Av[ pak ];
			a0I = Av[ pak + 1 ];
			tR += ( a0R * a0R ) + ( a0I * a0I );
		}
		if ( nota && tR - tR !== 0.0 ) {
			// Not finite: the rest of the triangle in the reference order, with its skips (diagonal cells from row j on)...
			reference( upper, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC, j );
			return C;
		}
		pc = oC + ( j * sc1 ) + ( j * sc2 );
		if ( beta === 0.0 ) {
			Cv[ pc ] = alpha * tR;
		} else {
			Cv[ pc ] = ( alpha * tR ) + ( beta * Cv[ pc ] );
		}
		Cv[ pc + 1 ] = 0.0;
	}

	const nb = N - ( N % 2 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * ar );
			pb1 = pb0 + ar;

			// Full 2x2 tiles strictly above the diagonal (rows i,i+1 with i+1 < j).
			for ( i = 0; i + 2 <= j; i += 2 ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0;
				c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
				pa0 = oA + ( i * ar );
				pa1 = pa0 + ar;
				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0R = Av[ pa0 + pak ]; a0I = csa * Av[ pa0 + pak + 1 ];
					a1R = Av[ pa1 + pak ]; a1I = csa * Av[ pa1 + pak + 1 ];
					b0R = Av[ pb0 + pak ]; b0I = csb * Av[ pb0 + pak + 1 ];
					b1R = Av[ pb1 + pak ]; b1I = csb * Av[ pb1 + pak + 1 ];
					c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
					c10R += ( a1R * b0R ) - ( a1I * b0I ); c10I += ( a1R * b0I ) + ( a1I * b0R );
					c01R += ( a0R * b1R ) - ( a0I * b1I ); c01I += ( a0R * b1I ) + ( a0I * b1R );
					c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				if ( beta === 0.0 ) {
					Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I );
					Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I );
					Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I );
					Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I );
				} else {
					tR = Cv[ pc ]; tI = Cv[ pc + 1 ]; Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 ]; tI = Cv[ pc + sc1 + 1 ]; Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc2 ]; tI = Cv[ pc + sc2 + 1 ]; Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 + sc2 ]; tI = Cv[ pc + sc1 + sc2 + 1 ]; Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I ) + mixed.rmulIm( beta, tR, tI );
				}
			}

			// Diagonal-straddling fringe for columns j, j+1 (scalar, exact bounds).
			for ( ii = i; ii < j; ii++ ) {
				offdiag( ii, j );
			}
			for ( ii = i; ii < j + 1; ii++ ) {
				offdiag( ii, j + 1 );
			}
		}

		// Remainder column (N odd): full column, exact triangle bounds.
		for ( j = nb; j < N; j++ ) {
			for ( ii = 0; ii < j; ii++ ) {
				offdiag( ii, j );
			}
		}
	} else {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * ar );
			pb1 = pb0 + ar;

			// Diagonal block (rows j..j+1 within columns j, j+1; the diagonal is done).
			offdiag( j + 1, j );

			// Full 2x2 tiles strictly below the diagonal block (rows i>=j+2).
			for ( i = j + 2; i + 2 <= N; i += 2 ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0;
				c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
				pa0 = oA + ( i * ar );
				pa1 = pa0 + ar;
				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0R = Av[ pa0 + pak ]; a0I = csa * Av[ pa0 + pak + 1 ];
					a1R = Av[ pa1 + pak ]; a1I = csa * Av[ pa1 + pak + 1 ];
					b0R = Av[ pb0 + pak ]; b0I = csb * Av[ pb0 + pak + 1 ];
					b1R = Av[ pb1 + pak ]; b1I = csb * Av[ pb1 + pak + 1 ];
					c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
					c10R += ( a1R * b0R ) - ( a1I * b0I ); c10I += ( a1R * b0I ) + ( a1I * b0R );
					c01R += ( a0R * b1R ) - ( a0I * b1I ); c01I += ( a0R * b1I ) + ( a0I * b1R );
					c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				if ( beta === 0.0 ) {
					Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I );
					Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I );
					Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I );
					Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I );
				} else {
					tR = Cv[ pc ]; tI = Cv[ pc + 1 ]; Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 ]; tI = Cv[ pc + sc1 + 1 ]; Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc2 ]; tI = Cv[ pc + sc2 + 1 ]; Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 + sc2 ]; tI = Cv[ pc + sc1 + sc2 + 1 ]; Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I ) + mixed.rmulIm( beta, tR, tI );
				}
			}

			// Remainder rows i..N-1 for columns j, j+1 (scalar).
			for ( ii = i; ii < N; ii++ ) {
				offdiag( ii, j );
			}
			for ( ii = i; ii < N; ii++ ) {
				offdiag( ii, j + 1 );
			}
		}

		// Remainder column (N odd): only its diagonal cell, already done.
	}
	return C;

	// Off-diagonal cell (ii,jj): C(ii,jj) = alpha*sum + beta*C(ii,jj).
	/**
	* Computes and stores one off-diagonal entry C(ii,jj).
	*
	* @private
	* @param {number} ii - row index of `C` (0-based)
	* @param {number} jj - column index of `C` (0-based)
	*/
	function offdiag( ii, jj ) {
		let cR, cI, aR, aI, bR, bI, p, ll;
		const pi = oA + ( ii * ar );
		const pj = oA + ( jj * ar );
		cR = 0.0;
		cI = 0.0;
		for ( ll = 0; ll < K; ll++ ) {
			p = ll * ak;
			aR = Av[ pi + p ]; aI = csa * Av[ pi + p + 1 ];
			bR = Av[ pj + p ]; bI = csb * Av[ pj + p + 1 ];
			cR += ( aR * bR ) - ( aI * bI );
			cI += ( aR * bI ) + ( aI * bR );
		}
		const d = oC + ( ii * sc1 ) + ( jj * sc2 );
		if ( beta === 0.0 ) {
			Cv[ d ] = mixed.rmulRe( alpha, cR, cI );
			Cv[ d + 1 ] = mixed.rmulIm( alpha, cR, cI );
		} else {
			const oR = Cv[ d ];
			const oI = Cv[ d + 1 ];
			Cv[ d ] = mixed.rmulRe( alpha, cR, cI ) + mixed.rmulRe( beta, oR, oI );
			Cv[ d + 1 ] = mixed.rmulIm( alpha, cR, cI ) + mixed.rmulIm( beta, oR, oI );
		}
	}
}


// EXPORTS //

export default zherk;
