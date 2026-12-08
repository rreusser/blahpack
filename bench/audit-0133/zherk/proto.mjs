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

import { reinterpret } from '../../../lib/util.js';
import mixed from '../../../lib/mixed.js';


/**
* PROTO (ticket 0133): trans = 'no-transpose' in the reference order. Beta first (DBLE on the diagonal), then
* C(i,j) = C(i,j) + TEMP*A(i,l), TEMP = alpha*conj(A(j,l)), l = 0..K-1; diagonal C(j,j) = DBLE(C(j,j)) + DBLE(TEMP*A(j,l)).
* 2x2 complex tile whose accumulators start from C. A row of A that is not finite (detected through the diagonal) runs the
* reference loop with its skip of a zero A(j,l) (ticket 0156).
*/
function axpyN( upper, N, K, alpha, Av, sa1, sa2, oA, beta, C, Cv, sc1, sc2, oC ) {
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I, a0R, a0I, a1R, a1I, t0R;
	let t0I, t1R, t1I, x, y, pa0, pa1, pb0, pb1, pak, pc, chk, tt, p, i, j, l, ii, jj, pw;

	// Beta, as the reference applies it...
	for ( j = 0; j < N; j++ ) {
		const i0 = ( upper ) ? 0 : j;
		const i1 = ( upper ) ? j + 1 : N;
		p = oC + ( i0 * sc1 ) + ( j * sc2 );
		for ( i = i0; i < i1; i++ ) {
			if ( beta === 0.0 ) {
				Cv[ p ] = 0.0;
				Cv[ p + 1 ] = 0.0;
			} else if ( i === j ) {
				Cv[ p ] = ( beta === 1.0 ) ? Cv[ p ] : beta * Cv[ p ];
				Cv[ p + 1 ] = 0.0;
			} else if ( beta !== 1.0 ) {
				x = Cv[ p ];
				y = Cv[ p + 1 ];
				Cv[ p ] = mixed.rmulRe( beta, x, y );
				Cv[ p + 1 ] = mixed.rmulIm( beta, x, y );
			}
			p += sc1;
		}
	}

	// Diagonal first; a non-finite result flags a row of A that is not finite...
	chk = 0.0;
	for ( jj = 0; jj < N; jj++ ) {
		p = oC + ( jj * sc1 ) + ( jj * sc2 );
		pb0 = oA + ( jj * sa1 );
		tt = Cv[ p ];
		for ( l = 0; l < K; l++ ) {
			pak = pb0 + ( l * sa2 );
			x = Av[ pak ];
			y = -Av[ pak + 1 ];
			t0R = mixed.rmulRe( alpha, x, y );
			t0I = mixed.rmulIm( alpha, x, y );
			tt += ( t0R * x ) - ( t0I * Av[ pak + 1 ] );
		}
		Cv[ p ] = tt;
		chk += tt * 0.0;
	}
	if ( chk !== 0.0 ) {
		reference( upper, N, K, alpha, Av, sa1, sa2, oA, Cv, sc1, sc2, oC );
		return C;
	}

	if ( SCRATCH.length < 4 * K ) {
		SCRATCH = new Float64Array( 4 * K );
	}
	const W = SCRATCH; // TEMP = alpha*conj(A(j+c,l)) for the current two columns
	const nb = N - ( N % 2 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * sa1 );
			pb1 = pb0 + sa1;
			fill( pb0 );
			for ( i = 0; i + 2 <= j; i += 2 ) {
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				c00R = Cv[ pc ]; c00I = Cv[ pc + 1 ]; c10R = Cv[ pc + sc1 ]; c10I = Cv[ pc + sc1 + 1 ];
				c01R = Cv[ pc + sc2 ]; c01I = Cv[ pc + sc2 + 1 ]; c11R = Cv[ pc + sc1 + sc2 ]; c11I = Cv[ pc + sc1 + sc2 + 1 ];
				pa0 = oA + ( i * sa1 ); pa1 = pa0 + sa1;
				for ( l = 0; l < K; l++ ) {
					pak = l * sa2;
					a0R = Av[ pa0 + pak ]; a0I = Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = Av[ pa1 + pak + 1 ];
					pw = 4 * l; t0R = W[ pw ]; t0I = W[ pw + 1 ];
					t1R = W[ pw + 2 ]; t1I = W[ pw + 3 ];
					c00R += ( t0R * a0R ) - ( t0I * a0I ); c00I += ( t0R * a0I ) + ( t0I * a0R );
					c10R += ( t0R * a1R ) - ( t0I * a1I ); c10I += ( t0R * a1I ) + ( t0I * a1R );
					c01R += ( t1R * a0R ) - ( t1I * a0I ); c01I += ( t1R * a0I ) + ( t1I * a0R );
					c11R += ( t1R * a1R ) - ( t1I * a1I ); c11I += ( t1R * a1I ) + ( t1I * a1R );
				}
				Cv[ pc ] = c00R; Cv[ pc + 1 ] = c00I; Cv[ pc + sc1 ] = c10R; Cv[ pc + sc1 + 1 ] = c10I;
				Cv[ pc + sc2 ] = c01R; Cv[ pc + sc2 + 1 ] = c01I; Cv[ pc + sc1 + sc2 ] = c11R; Cv[ pc + sc1 + sc2 + 1 ] = c11I;
			}
			for ( ii = i; ii < j; ii++ ) {
				cell( ii, j );
			}
			for ( ii = i; ii < j + 1; ii++ ) {
				cell( ii, j + 1 );
			}
		}
		for ( j = nb; j < N; j++ ) {
			for ( ii = 0; ii < j; ii++ ) {
				cell( ii, j );
			}
		}
		return C;
	}
	for ( j = 0; j < nb; j += 2 ) {
		pb0 = oA + ( j * sa1 );
		pb1 = pb0 + sa1;
		fill( pb0 );
		cell( j + 1, j );
		for ( i = j + 2; i + 2 <= N; i += 2 ) {
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			c00R = Cv[ pc ]; c00I = Cv[ pc + 1 ]; c10R = Cv[ pc + sc1 ]; c10I = Cv[ pc + sc1 + 1 ];
			c01R = Cv[ pc + sc2 ]; c01I = Cv[ pc + sc2 + 1 ]; c11R = Cv[ pc + sc1 + sc2 ]; c11I = Cv[ pc + sc1 + sc2 + 1 ];
			pa0 = oA + ( i * sa1 ); pa1 = pa0 + sa1;
			for ( l = 0; l < K; l++ ) {
				pak = l * sa2;
				a0R = Av[ pa0 + pak ]; a0I = Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = Av[ pa1 + pak + 1 ];
				pw = 4 * l; t0R = W[ pw ]; t0I = W[ pw + 1 ];
				t1R = W[ pw + 2 ]; t1I = W[ pw + 3 ];
				c00R += ( t0R * a0R ) - ( t0I * a0I ); c00I += ( t0R * a0I ) + ( t0I * a0R );
				c10R += ( t0R * a1R ) - ( t0I * a1I ); c10I += ( t0R * a1I ) + ( t0I * a1R );
				c01R += ( t1R * a0R ) - ( t1I * a0I ); c01I += ( t1R * a0I ) + ( t1I * a0R );
				c11R += ( t1R * a1R ) - ( t1I * a1I ); c11I += ( t1R * a1I ) + ( t1I * a1R );
			}
			Cv[ pc ] = c00R; Cv[ pc + 1 ] = c00I; Cv[ pc + sc1 ] = c10R; Cv[ pc + sc1 + 1 ] = c10I;
			Cv[ pc + sc2 ] = c01R; Cv[ pc + sc2 + 1 ] = c01I; Cv[ pc + sc1 + sc2 ] = c11R; Cv[ pc + sc1 + sc2 + 1 ] = c11I;
		}
		for ( ii = i; ii < N; ii++ ) {
			cell( ii, j );
		}
		for ( ii = i; ii < N; ii++ ) {
			cell( ii, j + 1 );
		}
	}
	for ( j = nb; j < N; j++ ) {
		for ( ii = j + 1; ii < N; ii++ ) {
			cell( ii, j );
		}
	}
	return C;

	function fill( q0 ) {
		for ( let m = 0; m < K; m++ ) {
			const u = q0 + ( m * sa2 );
			const v = u + sa1;
			W[ 4 * m ] = mixed.rmulRe( alpha, Av[ u ], -Av[ u + 1 ] );
			W[ ( 4 * m ) + 1 ] = mixed.rmulIm( alpha, Av[ u ], -Av[ u + 1 ] );
			W[ ( 4 * m ) + 2 ] = mixed.rmulRe( alpha, Av[ v ], -Av[ v + 1 ] );
			W[ ( 4 * m ) + 3 ] = mixed.rmulIm( alpha, Av[ v ], -Av[ v + 1 ] );
		}
	}

	function cell( ii, jj ) {
		const q = oC + ( ii * sc1 ) + ( jj * sc2 );
		const pi = oA + ( ii * sa1 );
		const pj = oA + ( jj * sa1 );
		let cR = Cv[ q ];
		let cI = Cv[ q + 1 ];
		for ( let m = 0; m < K; m++ ) {
			const u = pj + ( m * sa2 );
			const v = pi + ( m * sa2 );
			const tR = mixed.rmulRe( alpha, Av[ u ], -Av[ u + 1 ] );
			const tI = mixed.rmulIm( alpha, Av[ u ], -Av[ u + 1 ] );
			cR += ( tR * Av[ v ] ) - ( tI * Av[ v + 1 ] );
			cI += ( tR * Av[ v + 1 ] ) + ( tI * Av[ v ] );
		}
		Cv[ q ] = cR;
		Cv[ q + 1 ] = cI;
	}
}

/**
* PROTO: reference no-transpose loop for the off-diagonal part (beta and the diagonal already done), with the skip of a zero A(j,l).
*/
function reference( upper, N, K, alpha, Av, sa1, sa2, oA, Cv, sc1, sc2, oC ) {
	for ( let j = 0; j < N; j++ ) {
		const i0 = ( upper ) ? 0 : j + 1;
		const i1 = ( upper ) ? j : N;
		for ( let l = 0; l < K; l++ ) {
			const pj = oA + ( j * sa1 ) + ( l * sa2 );
			const x = Av[ pj ];
			const y = -Av[ pj + 1 ];
			if ( x !== 0.0 || y !== 0.0 ) {
				const tR = mixed.rmulRe( alpha, x, y );
				const tI = mixed.rmulIm( alpha, x, y );
				let q = oC + ( i0 * sc1 ) + ( j * sc2 );
				let v = oA + ( i0 * sa1 ) + ( l * sa2 );
				for ( let i = i0; i < i1; i++ ) {
					Cv[ q ] += ( tR * Av[ v ] ) - ( tI * Av[ v + 1 ] );
					Cv[ q + 1 ] += ( tR * Av[ v + 1 ] ) + ( tI * Av[ v ] );
					q += sc1;
					v += sa1;
				}
			}
		}
	}
}


// Module-level workspace for the per-column-block temps (grown on demand; avoids a per-call allocation)...
let SCRATCH = new Float64Array( 1024 );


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

	// No multiply (alpha==0 or K==0, and beta!=1): scale the stored triangle
	// by beta, forcing the diagonal real (imag=0). Reference DBLE semantics.
	// PROTO: conjugate-transpose with K = 0 still forms C = alpha*0 (+ beta*C), as the reference does...
	if ( alpha === 0.0 || ( nota && K === 0 ) ) {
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

	// PROTO (ticket 0133): no-transpose in the reference's per-element (axpy) order...
	if ( nota ) {
		return axpyN( upper, N, K, alpha, Av, strideA1 * 2, strideA2 * 2, oA, beta, C, Cv, sc1, sc2, oC );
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
			diag( j );
			for ( ii = i; ii < j + 1; ii++ ) {
				offdiag( ii, j + 1 );
			}
			diag( j + 1 );
		}

		// Remainder column (N odd): full column, exact triangle bounds.
		for ( j = nb; j < N; j++ ) {
			for ( ii = 0; ii < j; ii++ ) {
				offdiag( ii, j );
			}
			diag( j );
		}
	} else {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * ar );
			pb1 = pb0 + ar;

			// Diagonal block (rows j..j+1 within columns j, j+1).
			diag( j );
			offdiag( j + 1, j );
			diag( j + 1 );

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

		// Remainder column (N odd): rows j..N-1, exact triangle bounds.
		for ( j = nb; j < N; j++ ) {
			diag( j );
			for ( ii = j + 1; ii < N; ii++ ) {
				offdiag( ii, j );
			}
		}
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

	// Diagonal cell (jj,jj): real sum of squares; imag forced to zero.
	/**
	* Computes and stores one diagonal entry C(jj,jj), whose imaginary part is zero.
	*
	* @private
	* @param {number} jj - row and column index of the diagonal entry of `C` (0-based)
	*/
	function diag( jj ) {
		let rt, re, im, p, ll;
		const pj = oA + ( jj * ar );
		rt = 0.0;
		for ( ll = 0; ll < K; ll++ ) {
			p = ll * ak;
			re = Av[ pj + p ];
			im = Av[ pj + p + 1 ];
			rt += ( re * re ) + ( im * im );
		}
		const d = oC + ( jj * sc1 ) + ( jj * sc2 );
		if ( beta === 0.0 ) {
			Cv[ d ] = alpha * rt;
		} else {
			Cv[ d ] = ( alpha * rt ) + ( beta * Cv[ d ] );
		}
		Cv[ d + 1 ] = 0.0;
	}
}


// EXPORTS //

export default zherk;
