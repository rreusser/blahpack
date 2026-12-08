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

// MODULES //

import { reinterpret, real, imag } from '../../../util.js';


// VARIABLES //

// K-strip length; PB holds alpha*op(B)(l,j) for one strip of two columns, interleaved by l (fixed size, not workspace):
const KS = 1024;
const PB = new Float64Array( 4 * KS );


// FUNCTIONS //

/**
* Computes `C := alpha*A*op(B) + beta*C` in the reference's axpy order: each element of C starts as `beta*C` (zero when `beta = 0`, untouched when `beta = 1`), then gains `temp*A(i,l)` for `l = 0, ..., K-1` in turn, with `temp = alpha*op(B)(l,j)`.
*
* ## Notes
*
* -   A 2x2 tile of C is held in registers over one strip of `KS` terms. `temp` for the tile's two columns is computed once per strip into `PB` and reused by every row pair. C is stored between strips and reloaded, which is exact, so the order per element is the reference's.
*
* @private
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {PositiveInteger} K - inner dimension
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Complex128Array} A - complex input matrix
* @param {integer} ar - stride (in doubles) between rows of A
* @param {integer} ak - stride (in doubles) between columns of A
* @param {NonNegativeInteger} oA - offset (in doubles) of A
* @param {Complex128Array} B - complex input matrix
* @param {integer} bk - stride (in doubles) between rows of op(B)
* @param {integer} bn - stride (in doubles) between columns of op(B)
* @param {NonNegativeInteger} oB - offset (in doubles) of B
* @param {number} csb - `-1` to conjugate B, else `1`
* @param {number} betaR - real part of beta
* @param {number} betaI - imaginary part of beta
* @param {Complex128Array} C - complex input/output matrix
* @param {integer} sc1 - stride (in doubles) between rows of C
* @param {integer} sc2 - stride (in doubles) between columns of C
* @param {NonNegativeInteger} oC - offset (in doubles) of C
*/
function axpyForm( M, N, K, alphaR, alphaI, A, ar, ak, oA, B, bk, bn, oB, csb, betaR, betaI, C, sc1, sc2, oC ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I, a0R, a0I, a1R, a1I;
	let t0R, t0I, t1R, t1I, bR, bI, pa0, pa1, pb0, pb1, pak, pc, pcc, cR, cI;
	let tR, tI, aR, aI, pa, pb, l0, kn, i, j, l, q, h;

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const bZero = ( betaR === 0.0 && betaI === 0.0 );
	const bOne = ( betaR === 1.0 && betaI === 0.0 );
	const mb = M - ( M % 2 );
	const nb = N - ( N % 2 );

	// Column pairs, over K in strips:
	for ( j = 0; j < nb; j += 2 ) {
		for ( l0 = 0; l0 < K; l0 += KS ) {
			kn = ( K - l0 < KS ) ? K - l0 : KS;
			pb0 = oB + ( j * bn ) + ( l0 * bk );
			pb1 = pb0 + bn;

			// TEMP = ALPHA*op(B)(l,j) for both columns:
			for ( l = 0, q = 0; l < kn; l++, q += 4 ) {
				bR = Bv[ pb0 + ( l * bk ) ];
				bI = csb * Bv[ pb0 + ( l * bk ) + 1 ];
				PB[ q ] = ( alphaR * bR ) - ( alphaI * bI );
				PB[ q + 1 ] = ( alphaR * bI ) + ( alphaI * bR );
				bR = Bv[ pb1 + ( l * bk ) ];
				bI = csb * Bv[ pb1 + ( l * bk ) + 1 ];
				PB[ q + 2 ] = ( alphaR * bR ) - ( alphaI * bI );
				PB[ q + 3 ] = ( alphaR * bI ) + ( alphaI * bR );
			}
			for ( i = 0; i < mb; i += 2 ) {
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				pcc = pc + sc2;
				if ( l0 === 0 && bZero ) {
					c00R = 0.0;
					c00I = 0.0;
					c10R = 0.0;
					c10I = 0.0;
					c01R = 0.0;
					c01I = 0.0;
					c11R = 0.0;
					c11I = 0.0;
				} else {
					c00R = Cv[ pc ];
					c00I = Cv[ pc + 1 ];
					c10R = Cv[ pc + sc1 ];
					c10I = Cv[ pc + sc1 + 1 ];
					c01R = Cv[ pcc ];
					c01I = Cv[ pcc + 1 ];
					c11R = Cv[ pcc + sc1 ];
					c11I = Cv[ pcc + sc1 + 1 ];
					if ( l0 === 0 && !bOne ) {
						cR = c00R; c00R = ( betaR * cR ) - ( betaI * c00I ); c00I = ( betaR * c00I ) + ( betaI * cR );
						cR = c10R; c10R = ( betaR * cR ) - ( betaI * c10I ); c10I = ( betaR * c10I ) + ( betaI * cR );
						cR = c01R; c01R = ( betaR * cR ) - ( betaI * c01I ); c01I = ( betaR * c01I ) + ( betaI * cR );
						cR = c11R; c11R = ( betaR * cR ) - ( betaI * c11I ); c11I = ( betaR * c11I ) + ( betaI * cR );
					}
				}
				pa0 = oA + ( i * ar ) + ( l0 * ak );
				pa1 = pa0 + ar;
				for ( l = 0, q = 0; l < kn; l++, q += 4 ) {
					pak = l * ak;
					a0R = Av[ pa0 + pak ];
					a0I = Av[ pa0 + pak + 1 ];
					a1R = Av[ pa1 + pak ];
					a1I = Av[ pa1 + pak + 1 ];
					t0R = PB[ q ];
					t0I = PB[ q + 1 ];
					t1R = PB[ q + 2 ];
					t1I = PB[ q + 3 ];
					c00R += ( t0R * a0R ) - ( t0I * a0I );
					c00I += ( t0R * a0I ) + ( t0I * a0R );
					c10R += ( t0R * a1R ) - ( t0I * a1I );
					c10I += ( t0R * a1I ) + ( t0I * a1R );
					c01R += ( t1R * a0R ) - ( t1I * a0I );
					c01I += ( t1R * a0I ) + ( t1I * a0R );
					c11R += ( t1R * a1R ) - ( t1I * a1I );
					c11I += ( t1R * a1I ) + ( t1I * a1R );
				}
				Cv[ pc ] = c00R;
				Cv[ pc + 1 ] = c00I;
				Cv[ pc + sc1 ] = c10R;
				Cv[ pc + sc1 + 1 ] = c10I;
				Cv[ pcc ] = c01R;
				Cv[ pcc + 1 ] = c01I;
				Cv[ pcc + sc1 ] = c11R;
				Cv[ pcc + sc1 + 1 ] = c11I;
			}

			// Edge row (M odd), both columns of the pair:
			for ( i = mb; i < M; i++ ) {
				pa = oA + ( i * ar ) + ( l0 * ak );
				for ( h = 0; h < 2; h++ ) {
					pc = oC + ( i * sc1 ) + ( ( j + h ) * sc2 );
					if ( l0 === 0 && bZero ) {
						cR = 0.0;
						cI = 0.0;
					} else {
						cR = Cv[ pc ];
						cI = Cv[ pc + 1 ];
						if ( l0 === 0 && !bOne ) {
							tR = cR;
							cR = ( betaR * tR ) - ( betaI * cI );
							cI = ( betaR * cI ) + ( betaI * tR );
						}
					}
					for ( l = 0, q = 2 * h; l < kn; l++, q += 4 ) {
						aR = Av[ pa + ( l * ak ) ];
						aI = Av[ pa + ( l * ak ) + 1 ];
						tR = PB[ q ];
						tI = PB[ q + 1 ];
						cR += ( tR * aR ) - ( tI * aI );
						cI += ( tR * aI ) + ( tI * aR );
					}
					Cv[ pc ] = cR;
					Cv[ pc + 1 ] = cI;
				}
			}
		}
	}

	// Edge column (N odd), all rows:
	for ( j = nb; j < N; j++ ) {
		pb = oB + ( j * bn );
		for ( i = 0; i < M; i++ ) {
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			if ( bZero ) {
				cR = 0.0;
				cI = 0.0;
			} else {
				cR = Cv[ pc ];
				cI = Cv[ pc + 1 ];
				if ( !bOne ) {
					tR = cR;
					cR = ( betaR * tR ) - ( betaI * cI );
					cI = ( betaR * cI ) + ( betaI * tR );
				}
			}
			pa = oA + ( i * ar );
			for ( l = 0; l < K; l++ ) {
				bR = Bv[ pb + ( l * bk ) ];
				bI = csb * Bv[ pb + ( l * bk ) + 1 ];
				tR = ( alphaR * bR ) - ( alphaI * bI );
				tI = ( alphaR * bI ) + ( alphaI * bR );
				aR = Av[ pa + ( l * ak ) ];
				aI = Av[ pa + ( l * ak ) + 1 ];
				cR += ( tR * aR ) - ( tI * aI );
				cI += ( tR * aI ) + ( tI * aR );
			}
			Cv[ pc ] = cR;
			Cv[ pc + 1 ] = cI;
		}
	}
}

/**
* Computes `C := alpha*op(A)*op(B) + beta*C` with `op(A) = A**T` or `A**H` in the reference's dot order: `temp` sums `op(A)(i,l)*op(B)(l,j)` from zero for `l = 0, ..., K-1`, then `C = alpha*temp` (when `beta = 0`) or `C = alpha*temp + beta*C`, the two complex products formed first and then added.
*
* ## Notes
*
* -   A 2x2 tile of C is accumulated in registers over the whole K loop; row and column remainders fall to a scalar dot product.
*
* @private
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {NonNegativeInteger} K - inner dimension
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Complex128Array} A - complex input matrix
* @param {integer} ar - stride (in doubles) between rows of op(A)
* @param {integer} ak - stride (in doubles) between columns of op(A)
* @param {NonNegativeInteger} oA - offset (in doubles) of A
* @param {number} csa - `-1` to conjugate A, else `1`
* @param {Complex128Array} B - complex input matrix
* @param {integer} bk - stride (in doubles) between rows of op(B)
* @param {integer} bn - stride (in doubles) between columns of op(B)
* @param {NonNegativeInteger} oB - offset (in doubles) of B
* @param {number} csb - `-1` to conjugate B, else `1`
* @param {number} betaR - real part of beta
* @param {number} betaI - imaginary part of beta
* @param {Complex128Array} C - complex input/output matrix
* @param {integer} sc1 - stride (in doubles) between rows of C
* @param {integer} sc2 - stride (in doubles) between columns of C
* @param {NonNegativeInteger} oC - offset (in doubles) of C
*/
function dotForm( M, N, K, alphaR, alphaI, A, ar, ak, oA, csa, B, bk, bn, oB, csb, betaR, betaI, C, sc1, sc2, oC ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I, a0R, a0I, a1R, a1I, b0R;
	let b0I, b1R, b1I, pa0, pa1, pb0, pb1, pak, pbk, pc, pcc, sR, sI, cR, cI;
	let tR, tI, aR, aI, bR, bI, pa, pb, i, j, l;

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const bZero = ( betaR === 0.0 && betaI === 0.0 );
	const mb = M - ( M % 2 );
	const nb = N - ( N % 2 );

	// Main 2x2 register-tiled loop:
	for ( j = 0; j < nb; j += 2 ) {
		pb0 = oB + ( j * bn );
		pb1 = pb0 + bn;
		for ( i = 0; i < mb; i += 2 ) {
			c00R = 0.0;
			c00I = 0.0;
			c01R = 0.0;
			c01I = 0.0;
			c10R = 0.0;
			c10I = 0.0;
			c11R = 0.0;
			c11I = 0.0;
			pa0 = oA + ( i * ar );
			pa1 = pa0 + ar;
			for ( l = 0; l < K; l++ ) {
				pak = l * ak;
				pbk = l * bk;
				a0R = Av[ pa0 + pak ];
				a0I = csa * Av[ pa0 + pak + 1 ];
				a1R = Av[ pa1 + pak ];
				a1I = csa * Av[ pa1 + pak + 1 ];
				b0R = Bv[ pb0 + pbk ];
				b0I = csb * Bv[ pb0 + pbk + 1 ];
				b1R = Bv[ pb1 + pbk ];
				b1I = csb * Bv[ pb1 + pbk + 1 ];
				c00R += ( a0R * b0R ) - ( a0I * b0I );
				c00I += ( a0R * b0I ) + ( a0I * b0R );
				c10R += ( a1R * b0R ) - ( a1I * b0I );
				c10I += ( a1R * b0I ) + ( a1I * b0R );
				c01R += ( a0R * b1R ) - ( a0I * b1I );
				c01I += ( a0R * b1I ) + ( a0I * b1R );
				c11R += ( a1R * b1R ) - ( a1I * b1I );
				c11I += ( a1R * b1I ) + ( a1I * b1R );
			}
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			if ( bZero ) {
				pcc = pc;
				Cv[ pcc ] = ( alphaR * c00R ) - ( alphaI * c00I );
				Cv[ pcc + 1 ] = ( alphaR * c00I ) + ( alphaI * c00R );
				Cv[ pcc + sc1 ] = ( alphaR * c10R ) - ( alphaI * c10I );
				Cv[ pcc + sc1 + 1 ] = ( alphaR * c10I ) + ( alphaI * c10R );
				pcc = pc + sc2;
				Cv[ pcc ] = ( alphaR * c01R ) - ( alphaI * c01I );
				Cv[ pcc + 1 ] = ( alphaR * c01I ) + ( alphaI * c01R );
				Cv[ pcc + sc1 ] = ( alphaR * c11R ) - ( alphaI * c11I );
				Cv[ pcc + sc1 + 1 ] = ( alphaR * c11I ) + ( alphaI * c11R );
			} else {
				pcc = pc;
				sR = c00R; sI = c00I; cR = Cv[ pcc ]; cI = Cv[ pcc + 1 ];
				Cv[ pcc ] = ( ( alphaR * sR ) - ( alphaI * sI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + 1 ] = ( ( alphaR * sI ) + ( alphaI * sR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				sR = c10R; sI = c10I; cR = Cv[ pcc + sc1 ]; cI = Cv[ pcc + sc1 + 1 ];
				Cv[ pcc + sc1 ] = ( ( alphaR * sR ) - ( alphaI * sI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + sc1 + 1 ] = ( ( alphaR * sI ) + ( alphaI * sR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				pcc = pc + sc2;
				sR = c01R; sI = c01I; cR = Cv[ pcc ]; cI = Cv[ pcc + 1 ];
				Cv[ pcc ] = ( ( alphaR * sR ) - ( alphaI * sI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + 1 ] = ( ( alphaR * sI ) + ( alphaI * sR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				sR = c11R; sI = c11I; cR = Cv[ pcc + sc1 ]; cI = Cv[ pcc + sc1 + 1 ];
				Cv[ pcc + sc1 ] = ( ( alphaR * sR ) - ( alphaI * sI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + sc1 + 1 ] = ( ( alphaR * sI ) + ( alphaI * sR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
			}
		}
	}

	// Edge rows [mb,M) of the column pairs, and every row of the edge column [nb,N) (scalar complex dot):
	for ( j = 0; j < N; j++ ) {
		pb = oB + ( j * bn );
		for ( i = ( j < nb ) ? mb : 0; i < M; i++ ) {
			tR = 0.0;
			tI = 0.0;
			pa = oA + ( i * ar );
			for ( l = 0; l < K; l++ ) {
				aR = Av[ pa + ( l * ak ) ];
				aI = csa * Av[ pa + ( l * ak ) + 1 ];
				bR = Bv[ pb + ( l * bk ) ];
				bI = csb * Bv[ pb + ( l * bk ) + 1 ];
				tR += ( aR * bR ) - ( aI * bI );
				tI += ( aR * bI ) + ( aI * bR );
			}
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			if ( bZero ) {
				Cv[ pc ] = ( alphaR * tR ) - ( alphaI * tI );
				Cv[ pc + 1 ] = ( alphaR * tI ) + ( alphaI * tR );
			} else {
				cR = Cv[ pc ];
				cI = Cv[ pc + 1 ];
				Cv[ pc ] = ( ( alphaR * tR ) - ( alphaI * tI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pc + 1 ] = ( ( alphaR * tI ) + ( alphaI * tR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
			}
		}
	}
}


// MAIN //

/**
* Performs one of the matrix-matrix operations C := α·op(A)·op(B) + β·C.
*
* ## Notes
*
* -   2x2 complex register-tiled kernel in the reference's order of operations, so results match reference BLAS bit for bit. With `op(A) = A` the reference adds each term into C in turn (`axpyForm`); otherwise it forms a dot product, then `alpha*temp + beta*C` (`dotForm`). The transpose is folded into effective row/column strides and conjugation into a hoisted +/-1 sign on the imaginary lane (`csa`, `csb`), never a per-element branch. The complex product uses the four-multiply / two-add form. See `bench/zgemm-opt/GEOMETRY.md` for the geometry sweep that settled the 2x2 tile, and `DIFFERENCES.md`.
*
* @private
* @param {TransposeOperation} transa - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {TransposeOperation} transb - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {NonNegativeInteger} M - rows of op(A) and C
* @param {NonNegativeInteger} N - columns of op(B) and C
* @param {NonNegativeInteger} K - columns of op(A) / rows of op(B)
* @param {Complex128} alpha - complex scalar
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - first dimension stride of A
* @param {integer} strideA2 - second dimension stride of A
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} B - complex input matrix
* @param {integer} strideB1 - first dimension stride of B
* @param {integer} strideB2 - second dimension stride of B
* @param {NonNegativeInteger} offsetB - starting index for B (in complex elements)
* @param {Complex128} beta - complex scalar
* @param {Complex128Array} C - complex input/output matrix
* @param {integer} strideC1 - first dimension stride of C
* @param {integer} strideC2 - second dimension stride of C
* @param {NonNegativeInteger} offsetC - starting index for C (in complex elements)
* @returns {Complex128Array} C
*/
function zgemm( transa, transb, M, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let pc, cR, cI, i, j;

	if ( M === 0 || N === 0 ) {
		return C;
	}
	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const betaR = real( beta );
	const betaI = imag( beta );

	// Quick return if (alpha=0 or K=0) and beta=1:
	if ( ( ( alphaR === 0.0 && alphaI === 0.0 ) || K === 0 ) && betaR === 1.0 && betaI === 0.0 ) {
		return C;
	}
	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );

	// Conjugation folds into a hoisted sign on the imaginary lane:
	const csa = ( transa === 'conjugate-transpose' ) ? -1.0 : 1.0;
	const csb = ( transb === 'conjugate-transpose' ) ? -1.0 : 1.0;

	// Double strides for interleaved storage:
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const oC = offsetC * 2;

	// Effective row/column strides fold the transpose into the access pattern:
	const ar = nota ? sa1 : sa2;
	const ak = nota ? sa2 : sa1;
	const bk = notb ? sb1 : sb2;
	const bn = notb ? sb2 : sb1;

	// When alpha=0, or K=0 with op(A)=A, C is only scaled by beta:
	if ( ( alphaR === 0.0 && alphaI === 0.0 ) || ( nota && K === 0 ) ) {
		const Cv = reinterpret( C, 0 );
		for ( j = 0; j < N; j++ ) {
			pc = oC + ( j * sc2 );
			if ( betaR === 0.0 && betaI === 0.0 ) {
				for ( i = 0; i < M; i++ ) {
					Cv[ pc ] = 0.0;
					Cv[ pc + 1 ] = 0.0;
					pc += sc1;
				}
			} else {
				for ( i = 0; i < M; i++ ) {
					cR = Cv[ pc ];
					cI = Cv[ pc + 1 ];
					Cv[ pc ] = ( betaR * cR ) - ( betaI * cI );
					Cv[ pc + 1 ] = ( betaR * cI ) + ( betaI * cR );
					pc += sc1;
				}
			}
		}
		return C;
	}
	if ( nota ) {
		axpyForm( M, N, K, alphaR, alphaI, A, ar, ak, offsetA * 2, B, bk, bn, offsetB * 2, csb, betaR, betaI, C, sc1, sc2, oC );
	} else {
		dotForm( M, N, K, alphaR, alphaI, A, ar, ak, offsetA * 2, csa, B, bk, bn, offsetB * 2, csb, betaR, betaI, C, sc1, sc2, oC );
	}
	return C;
}


// EXPORTS //

export default zgemm;
