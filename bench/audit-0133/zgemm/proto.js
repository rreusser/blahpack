// Prototype: the shipped 2x2 complex register-tiled zgemm, changed only where
// it broke the reference's per-element order (ticket 0133 audit).
//
// - op(A) = A (NN, NT, NC): the reference is an axpy form. Each element starts
//   as BETA*C (or ZERO, or C untouched when BETA = ONE), then
//   C = C + TEMP*A(i,l) with TEMP = ALPHA*op(B)(l,j), for l = 1..K in order.
//   The tile now loads C into its accumulators and uses TEMP, which is computed
//   once per (l, j) into a small packed buffer and reused over every row tile.
// - op(A) = A**T / A**H: the reference is a dot form, TEMP from zero over K,
//   then C = ALPHA*TEMP + BETA*C, i.e. the two complex products are formed
//   separately and then added. The shipped tile summed the four real products
//   left to right; that one line is changed.
// - K = 0 with BETA = ONE returns at once, as in the reference.

/* eslint-disable max-len, max-params, max-statements, max-depth */

import { reinterpret, real, imag } from '../../../lib/util.js';

let PB = new Float64Array( 4 * 64 );

function axpyForm( M, N, K, alphaR, alphaI, Av, ar, ak, oA, Bv, bk, bn, oB, csb, betaR, betaI, Cv, sc1, sc2, oC ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I, a0R, a0I, a1R, a1I;
	let t0R, t0I, t1R, t1I, bR, bI, pa0, pa1, pb0, pb1, pak, pc, pcc, i, j, l, q;
	let cR, cI, tR, tI, aR, aI, pa, pb;

	const bZero = ( betaR === 0.0 && betaI === 0.0 );
	const bOne = ( betaR === 1.0 && betaI === 0.0 );
	if ( PB.length < 4 * K ) {
		PB = new Float64Array( 4 * K );
	}
	const mb = M - ( M % 2 );
	const nb = N - ( N % 2 );

	for ( j = 0; j < nb; j += 2 ) {
		pb0 = oB + ( j * bn );
		pb1 = pb0 + bn;
		// TEMP = ALPHA*op(B)(l,j) for the two columns, interleaved by l:
		for ( l = 0, q = 0; l < K; l++, q += 4 ) {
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
			c00R = Cv[ pc ]; c00I = Cv[ pc + 1 ];
			c10R = Cv[ pc + sc1 ]; c10I = Cv[ pc + sc1 + 1 ];
			c01R = Cv[ pcc ]; c01I = Cv[ pcc + 1 ];
			c11R = Cv[ pcc + sc1 ]; c11I = Cv[ pcc + sc1 + 1 ];
			if ( bZero ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0;
				c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
			} else if ( !bOne ) {
				cR = c00R; c00R = ( betaR * cR ) - ( betaI * c00I ); c00I = ( betaR * c00I ) + ( betaI * cR );
				cR = c10R; c10R = ( betaR * cR ) - ( betaI * c10I ); c10I = ( betaR * c10I ) + ( betaI * cR );
				cR = c01R; c01R = ( betaR * cR ) - ( betaI * c01I ); c01I = ( betaR * c01I ) + ( betaI * cR );
				cR = c11R; c11R = ( betaR * cR ) - ( betaI * c11I ); c11I = ( betaR * c11I ) + ( betaI * cR );
			}
			pa0 = oA + ( i * ar );
			pa1 = pa0 + ar;
			for ( l = 0, q = 0; l < K; l++, q += 4 ) {
				pak = l * ak;
				a0R = Av[ pa0 + pak ]; a0I = Av[ pa0 + pak + 1 ];
				a1R = Av[ pa1 + pak ]; a1I = Av[ pa1 + pak + 1 ];
				t0R = PB[ q ]; t0I = PB[ q + 1 ]; t1R = PB[ q + 2 ]; t1I = PB[ q + 3 ];
				c00R += ( t0R * a0R ) - ( t0I * a0I ); c00I += ( t0R * a0I ) + ( t0I * a0R );
				c10R += ( t0R * a1R ) - ( t0I * a1I ); c10I += ( t0R * a1I ) + ( t0I * a1R );
				c01R += ( t1R * a0R ) - ( t1I * a0I ); c01I += ( t1R * a0I ) + ( t1I * a0R );
				c11R += ( t1R * a1R ) - ( t1I * a1I ); c11I += ( t1R * a1I ) + ( t1I * a1R );
			}
			Cv[ pc ] = c00R; Cv[ pc + 1 ] = c00I;
			Cv[ pc + sc1 ] = c10R; Cv[ pc + sc1 + 1 ] = c10I;
			Cv[ pcc ] = c01R; Cv[ pcc + 1 ] = c01I;
			Cv[ pcc + sc1 ] = c11R; Cv[ pcc + sc1 + 1 ] = c11I;
		}
		// Edge row (M odd), both columns of the pair:
		for ( i = mb; i < M; i++ ) {
			pa = oA + ( i * ar );
			for ( pcc = 0; pcc < 2; pcc++ ) {
				pc = oC + ( i * sc1 ) + ( ( j + pcc ) * sc2 );
				cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
				if ( bZero ) {
					cR = 0.0; cI = 0.0;
				} else if ( !bOne ) {
					tR = cR; cR = ( betaR * tR ) - ( betaI * cI ); cI = ( betaR * cI ) + ( betaI * tR );
				}
				for ( l = 0, q = 2 * pcc; l < K; l++, q += 4 ) {
					aR = Av[ pa + ( l * ak ) ]; aI = Av[ pa + ( l * ak ) + 1 ];
					tR = PB[ q ]; tI = PB[ q + 1 ];
					cR += ( tR * aR ) - ( tI * aI ); cI += ( tR * aI ) + ( tI * aR );
				}
				Cv[ pc ] = cR; Cv[ pc + 1 ] = cI;
			}
		}
	}
	// Edge column (N odd), all rows:
	for ( j = nb; j < N; j++ ) {
		pb = oB + ( j * bn );
		for ( i = 0; i < M; i++ ) {
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
			if ( bZero ) {
				cR = 0.0; cI = 0.0;
			} else if ( !bOne ) {
				tR = cR; cR = ( betaR * tR ) - ( betaI * cI ); cI = ( betaR * cI ) + ( betaI * tR );
			}
			pa = oA + ( i * ar );
			for ( l = 0; l < K; l++ ) {
				bR = Bv[ pb + ( l * bk ) ];
				bI = csb * Bv[ pb + ( l * bk ) + 1 ];
				tR = ( alphaR * bR ) - ( alphaI * bI );
				tI = ( alphaR * bI ) + ( alphaI * bR );
				aR = Av[ pa + ( l * ak ) ]; aI = Av[ pa + ( l * ak ) + 1 ];
				cR += ( tR * aR ) - ( tI * aI ); cI += ( tR * aI ) + ( tI * aR );
			}
			Cv[ pc ] = cR; Cv[ pc + 1 ] = cI;
		}
	}
}

// C = ALPHA*TEMP + BETA*C, the two complex products formed first:
function dotForm( M, N, K, alphaR, alphaI, Av, ar, ak, oA, csa, Bv, bk, bn, oB, csb, betaR, betaI, Cv, sc1, sc2, oC ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I, a0R, a0I, a1R, a1I, b0R;
	let b0I, b1R, b1I, pa0, pa1, pb0, pb1, pak, pbk, pc, pcc, cR, cI;
	let tR, tI, aR, aI, bR, bI, pa, pb, i, j, l, k;

	const bZero = ( betaR === 0.0 && betaI === 0.0 );
	const mb = M - ( M % 2 );
	const nb = N - ( N % 2 );

	for ( j = 0; j < nb; j += 2 ) {
		pb0 = oB + ( j * bn );
		pb1 = pb0 + bn;
		for ( i = 0; i < mb; i += 2 ) {
			c00R = 0.0; c00I = 0.0; c01R = 0.0; c01I = 0.0;
			c10R = 0.0; c10I = 0.0; c11R = 0.0; c11I = 0.0;
			pa0 = oA + ( i * ar );
			pa1 = pa0 + ar;
			for ( l = 0; l < K; l++ ) {
				pak = l * ak;
				pbk = l * bk;
				a0R = Av[ pa0 + pak ]; a0I = csa * Av[ pa0 + pak + 1 ];
				a1R = Av[ pa1 + pak ]; a1I = csa * Av[ pa1 + pak + 1 ];
				b0R = Bv[ pb0 + pbk ]; b0I = csb * Bv[ pb0 + pbk + 1 ];
				b1R = Bv[ pb1 + pbk ]; b1I = csb * Bv[ pb1 + pbk + 1 ];
				c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
				c10R += ( a1R * b0R ) - ( a1I * b0I ); c10I += ( a1R * b0I ) + ( a1I * b0R );
				c01R += ( a0R * b1R ) - ( a0I * b1I ); c01I += ( a0R * b1I ) + ( a0I * b1R );
				c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
			}
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			pcc = pc + sc2;
			if ( bZero ) {
				Cv[ pc ] = ( alphaR * c00R ) - ( alphaI * c00I ); Cv[ pc + 1 ] = ( alphaR * c00I ) + ( alphaI * c00R );
				Cv[ pc + sc1 ] = ( alphaR * c10R ) - ( alphaI * c10I ); Cv[ pc + sc1 + 1 ] = ( alphaR * c10I ) + ( alphaI * c10R );
				Cv[ pcc ] = ( alphaR * c01R ) - ( alphaI * c01I ); Cv[ pcc + 1 ] = ( alphaR * c01I ) + ( alphaI * c01R );
				Cv[ pcc + sc1 ] = ( alphaR * c11R ) - ( alphaI * c11I ); Cv[ pcc + sc1 + 1 ] = ( alphaR * c11I ) + ( alphaI * c11R );
			} else {
				cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
				Cv[ pc ] = ( ( alphaR * c00R ) - ( alphaI * c00I ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pc + 1 ] = ( ( alphaR * c00I ) + ( alphaI * c00R ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				cR = Cv[ pc + sc1 ]; cI = Cv[ pc + sc1 + 1 ];
				Cv[ pc + sc1 ] = ( ( alphaR * c10R ) - ( alphaI * c10I ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pc + sc1 + 1 ] = ( ( alphaR * c10I ) + ( alphaI * c10R ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				cR = Cv[ pcc ]; cI = Cv[ pcc + 1 ];
				Cv[ pcc ] = ( ( alphaR * c01R ) - ( alphaI * c01I ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + 1 ] = ( ( alphaR * c01I ) + ( alphaI * c01R ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				cR = Cv[ pcc + sc1 ]; cI = Cv[ pcc + sc1 + 1 ];
				Cv[ pcc + sc1 ] = ( ( alphaR * c11R ) - ( alphaI * c11I ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ pcc + sc1 + 1 ] = ( ( alphaR * c11I ) + ( alphaI * c11R ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
			}
		}
	}
	// Edge column [nb,N) over all rows, then edge row [mb,M) over [0,nb):
	for ( k = 0; k < 2; k++ ) {
		const j0 = ( k === 0 ) ? nb : 0;
		const j1 = ( k === 0 ) ? N : nb;
		const i0 = ( k === 0 ) ? 0 : mb;
		for ( j = j0; j < j1; j++ ) {
			pb = oB + ( j * bn );
			for ( i = i0; i < M; i++ ) {
				tR = 0.0; tI = 0.0;
				pa = oA + ( i * ar );
				for ( l = 0; l < K; l++ ) {
					aR = Av[ pa + ( l * ak ) ]; aI = csa * Av[ pa + ( l * ak ) + 1 ];
					bR = Bv[ pb + ( l * bk ) ]; bI = csb * Bv[ pb + ( l * bk ) + 1 ];
					tR += ( aR * bR ) - ( aI * bI );
					tI += ( aR * bI ) + ( aI * bR );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				if ( bZero ) {
					Cv[ pc ] = ( alphaR * tR ) - ( alphaI * tI );
					Cv[ pc + 1 ] = ( alphaR * tI ) + ( alphaI * tR );
				} else {
					cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
					Cv[ pc ] = ( ( alphaR * tR ) - ( alphaI * tI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
					Cv[ pc + 1 ] = ( ( alphaR * tI ) + ( alphaI * tR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
				}
			}
		}
	}
}

function scale( M, N, betaR, betaI, Cv, sc1, sc2, oC ) {
	let pc, cR, cI, i, j;
	for ( j = 0; j < N; j++ ) {
		pc = oC + ( j * sc2 );
		if ( betaR === 0.0 && betaI === 0.0 ) {
			for ( i = 0; i < M; i++ ) { Cv[ pc ] = 0.0; Cv[ pc + 1 ] = 0.0; pc += sc1; }
		} else {
			for ( i = 0; i < M; i++ ) {
				cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
				Cv[ pc ] = ( betaR * cR ) - ( betaI * cI );
				Cv[ pc + 1 ] = ( betaR * cI ) + ( betaI * cR );
				pc += sc1;
			}
		}
	}
}

function zgemm( transa, transb, M, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	if ( M === 0 || N === 0 ) {
		return C;
	}
	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const betaR = real( beta );
	const betaI = imag( beta );
	const aZero = ( alphaR === 0.0 && alphaI === 0.0 );
	if ( ( aZero || K === 0 ) && betaR === 1.0 && betaI === 0.0 ) {
		return C;
	}
	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );
	const csa = ( transa === 'conjugate-transpose' ) ? -1.0 : 1.0;
	const csb = ( transb === 'conjugate-transpose' ) ? -1.0 : 1.0;
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const ar = nota ? sa1 : sa2;
	const ak = nota ? sa2 : sa1;
	const bk = notb ? sb1 : sb2;
	const bn = notb ? sb2 : sb1;
	if ( aZero || ( nota && K === 0 ) ) {
		scale( M, N, betaR, betaI, Cv, strideC1 * 2, strideC2 * 2, offsetC * 2 );
	} else if ( nota ) {
		axpyForm( M, N, K, alphaR, alphaI, Av, ar, ak, offsetA * 2, Bv, bk, bn, offsetB * 2, csb, betaR, betaI, Cv, strideC1 * 2, strideC2 * 2, offsetC * 2 );
	} else {
		dotForm( M, N, K, alphaR, alphaI, Av, ar, ak, offsetA * 2, csa, Bv, bk, bn, offsetB * 2, csb, betaR, betaI, Cv, strideC1 * 2, strideC2 * 2, offsetC * 2 );
	}
	return C;
}

export default zgemm;
