/* eslint-disable */
// PROTO (ticket 0133 audit): zher2k in the reference's per-element order, keeping 2x2 complex register tiles.
import { reinterpret, real, imag } from '../../../lib/util.js';
import mixed from '../../../lib/mixed.js';

// Module-level workspace (grown on demand)...
let SCRATCH = new Float64Array( 1024 );

/**
* trans = 'no-transpose': beta first (DBLE on the diagonal), then for l = 0..K-1, TEMP1 = alpha*conj(B(j,l)), TEMP2 = conj(alpha*A(j,l)),
* C(i,j) = ( C(i,j) + A(i,l)*TEMP1 ) + B(i,l)*TEMP2, C(j,j) = DBLE(C(j,j)) + DBLE( A(j,l)*TEMP1 + B(j,l)*TEMP2 ).
* The tile's accumulators start from C; TEMP1/TEMP2 of the current two columns are formed once per column block into W.
*/
function notrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC ) {
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I, a0R, a0I, a1R, a1I, b0R, b0I, b1R, b1I;
	let uR, uI, vR, vI, pa0, pa1, pb0, pb1, pak, pbk, pw, pc, chk, tt, p, i, j, l, ii, jj, x, y, xr, xi, yr, yi;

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
	if ( alphaR - alphaR !== 0.0 || alphaI - alphaI !== 0.0 ) {
		reference( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, Cv, sc1, sc2, oC, true );
		return;
	}
	if ( SCRATCH.length < 8 * K ) {
		SCRATCH = new Float64Array( 8 * K );
	}
	const W = SCRATCH;

	// Diagonal first; a non-finite result flags a row of A or B that is not finite (ticket 0156)...
	chk = 0.0;
	for ( jj = 0; jj < N; jj++ ) {
		p = oC + ( jj * sc1 ) + ( jj * sc2 );
		tt = Cv[ p ];
		for ( l = 0; l < K; l++ ) {
			const qa = oA + ( jj * sa1 ) + ( l * sa2 );
			const qb = oB + ( jj * sb1 ) + ( l * sb2 );
			xr = Av[ qa ]; xi = Av[ qa + 1 ]; yr = Bv[ qb ]; yi = Bv[ qb + 1 ];
			uR = ( alphaR * yr ) - ( alphaI * ( -yi ) ); uI = ( alphaR * ( -yi ) ) + ( alphaI * yr );
			vR = ( alphaR * xr ) - ( alphaI * xi ); vI = -( ( alphaR * xi ) + ( alphaI * xr ) );
			tt += ( ( xr * uR ) - ( xi * uI ) ) + ( ( yr * vR ) - ( yi * vI ) );
		}
		Cv[ p ] = tt;
		chk += tt * 0.0;
	}
	if ( chk !== 0.0 ) {
		reference( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, Cv, sc1, sc2, oC, false );
		return;
	}

	const nb = N - ( N % 2 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			fill( j );
			for ( i = 0; i + 2 <= j; i += 2 ) {
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				c00R = Cv[ pc ]; c00I = Cv[ pc + 1 ]; c10R = Cv[ pc + sc1 ]; c10I = Cv[ pc + sc1 + 1 ];
				c01R = Cv[ pc + sc2 ]; c01I = Cv[ pc + sc2 + 1 ]; c11R = Cv[ pc + sc1 + sc2 ]; c11I = Cv[ pc + sc1 + sc2 + 1 ];
				pa0 = oA + ( i * sa1 ); pa1 = pa0 + sa1; pb0 = oB + ( i * sb1 ); pb1 = pb0 + sb1;
				for ( l = 0; l < K; l++ ) {
					pak = l * sa2; pbk = l * sb2; pw = l * 8;
					a0R = Av[ pa0 + pak ]; a0I = Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = Av[ pa1 + pak + 1 ];
					b0R = Bv[ pb0 + pbk ]; b0I = Bv[ pb0 + pbk + 1 ]; b1R = Bv[ pb1 + pbk ]; b1I = Bv[ pb1 + pbk + 1 ];
					uR = W[ pw + 0 ]; uI = W[ pw + 1 ]; vR = W[ pw + 2 ]; vI = W[ pw + 3 ];
					c00R = ( c00R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) ); c00I = ( c00I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
					c10R = ( c10R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) ); c10I = ( c10I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
					uR = W[ pw + 4 ]; uI = W[ pw + 5 ]; vR = W[ pw + 6 ]; vI = W[ pw + 7 ];
					c01R = ( c01R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) ); c01I = ( c01I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
					c11R = ( c11R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) ); c11I = ( c11I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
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
		return;
	}
	for ( j = 0; j < nb; j += 2 ) {
		fill( j );
		cell( j + 1, j );
		for ( i = j + 2; i + 2 <= N; i += 2 ) {
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			c00R = Cv[ pc ]; c00I = Cv[ pc + 1 ]; c10R = Cv[ pc + sc1 ]; c10I = Cv[ pc + sc1 + 1 ];
			c01R = Cv[ pc + sc2 ]; c01I = Cv[ pc + sc2 + 1 ]; c11R = Cv[ pc + sc1 + sc2 ]; c11I = Cv[ pc + sc1 + sc2 + 1 ];
			pa0 = oA + ( i * sa1 ); pa1 = pa0 + sa1; pb0 = oB + ( i * sb1 ); pb1 = pb0 + sb1;
			for ( l = 0; l < K; l++ ) {
				pak = l * sa2; pbk = l * sb2; pw = l * 8;
				a0R = Av[ pa0 + pak ]; a0I = Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = Av[ pa1 + pak + 1 ];
				b0R = Bv[ pb0 + pbk ]; b0I = Bv[ pb0 + pbk + 1 ]; b1R = Bv[ pb1 + pbk ]; b1I = Bv[ pb1 + pbk + 1 ];
				uR = W[ pw + 0 ]; uI = W[ pw + 1 ]; vR = W[ pw + 2 ]; vI = W[ pw + 3 ];
				c00R = ( c00R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) ); c00I = ( c00I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
				c10R = ( c10R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) ); c10I = ( c10I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
				uR = W[ pw + 4 ]; uI = W[ pw + 5 ]; vR = W[ pw + 6 ]; vI = W[ pw + 7 ];
				c01R = ( c01R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) ); c01I = ( c01I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
				c11R = ( c11R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) ); c11I = ( c11I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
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

	// W[8l..8l+7] = TEMP1(j), TEMP2(j), TEMP1(j+1), TEMP2(j+1) at step l...
	function fill( j0 ) {
		for ( let m = 0; m < K; m++ ) {
			for ( let c = 0; c < 2; c++ ) {
				const qa = oA + ( ( j0 + c ) * sa1 ) + ( m * sa2 );
				const qb = oB + ( ( j0 + c ) * sb1 ) + ( m * sb2 );
				const ar = Av[ qa ], ai = Av[ qa + 1 ], br = Bv[ qb ], bi = Bv[ qb + 1 ];
				const q = ( 8 * m ) + ( 4 * c );
				W[ q ] = ( alphaR * br ) - ( alphaI * ( -bi ) );
				W[ q + 1 ] = ( alphaR * ( -bi ) ) + ( alphaI * br );
				W[ q + 2 ] = ( alphaR * ar ) - ( alphaI * ai );
				W[ q + 3 ] = -( ( alphaR * ai ) + ( alphaI * ar ) );
			}
		}
	}

	function cell( ii, jj ) {
		const q = oC + ( ii * sc1 ) + ( jj * sc2 );
		let cR = Cv[ q ];
		let cI = Cv[ q + 1 ];
		for ( let m = 0; m < K; m++ ) {
			const qa = oA + ( jj * sa1 ) + ( m * sa2 ), qb = oB + ( jj * sb1 ) + ( m * sb2 );
			const ra = oA + ( ii * sa1 ) + ( m * sa2 ), rb = oB + ( ii * sb1 ) + ( m * sb2 );
			const br = Bv[ qb ], bi = Bv[ qb + 1 ], ar = Av[ qa ], ai = Av[ qa + 1 ];
			const t1R = ( alphaR * br ) - ( alphaI * ( -bi ) ), t1I = ( alphaR * ( -bi ) ) + ( alphaI * br );
			const t2R = ( alphaR * ar ) - ( alphaI * ai ), t2I = -( ( alphaR * ai ) + ( alphaI * ar ) );
			const xr = Av[ ra ], xi = Av[ ra + 1 ], yr = Bv[ rb ], yi = Bv[ rb + 1 ];
			cR = ( cR + ( ( xr * t1R ) - ( xi * t1I ) ) ) + ( ( yr * t2R ) - ( yi * t2I ) );
			cI = ( cI + ( ( xr * t1I ) + ( xi * t1R ) ) ) + ( ( yr * t2I ) + ( yi * t2R ) );
		}
		Cv[ q ] = cR;
		Cv[ q + 1 ] = cI;
	}
}

// Reference no-transpose loop (beta already applied), with the skip of a zero pair A(j,l), B(j,l). diag: also do the diagonal.
function reference( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, Cv, sc1, sc2, oC, diag ) {
	for ( let j = 0; j < N; j++ ) {
		const i0 = ( upper ) ? 0 : j;
		const i1 = ( upper ) ? j + 1 : N;
		for ( let l = 0; l < K; l++ ) {
			const qa = oA + ( j * sa1 ) + ( l * sa2 ), qb = oB + ( j * sb1 ) + ( l * sb2 );
			const ar = Av[ qa ], ai = Av[ qa + 1 ], br = Bv[ qb ], bi = Bv[ qb + 1 ];
			if ( ar !== 0.0 || ai !== 0.0 || br !== 0.0 || bi !== 0.0 ) {
				const t1R = ( alphaR * br ) - ( alphaI * ( -bi ) ), t1I = ( alphaR * ( -bi ) ) + ( alphaI * br );
				const t2R = ( alphaR * ar ) - ( alphaI * ai ), t2I = -( ( alphaR * ai ) + ( alphaI * ar ) );
				for ( let i = i0; i < i1; i++ ) {
					const q = oC + ( i * sc1 ) + ( j * sc2 );
					const ra = oA + ( i * sa1 ) + ( l * sa2 ), rb = oB + ( i * sb1 ) + ( l * sb2 );
					const xr = Av[ ra ], xi = Av[ ra + 1 ], yr = Bv[ rb ], yi = Bv[ rb + 1 ];
					if ( i === j ) {
						if ( diag ) {
							Cv[ q ] = Cv[ q ] + ( ( ( xr * t1R ) - ( xi * t1I ) ) + ( ( yr * t2R ) - ( yi * t2I ) ) );
							Cv[ q + 1 ] = 0.0;
						}
					} else {
						Cv[ q ] = ( Cv[ q ] + ( ( xr * t1R ) - ( xi * t1I ) ) ) + ( ( yr * t2R ) - ( yi * t2I ) );
						Cv[ q + 1 ] = ( Cv[ q + 1 ] + ( ( xr * t1I ) + ( xi * t1R ) ) ) + ( ( yr * t2I ) + ( yi * t2R ) );
					}
				}
			}
		}
	}
}

/**
* trans = 'conjugate-transpose': TEMP1 = sum conj(A(l,i))*B(l,j), TEMP2 = sum conj(B(l,i))*A(l,j) from zero, l in order; then
* C(i,j) = ( beta*C(i,j) + alpha*TEMP1 ) + conj(alpha)*TEMP2 (beta = 0: alpha*TEMP1 + conj(alpha)*TEMP2), diagonal real part only.
* 2x2 tile with two complex accumulators per cell (16 doubles).
*/
function ctrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC ) {
	let s00R, s00I, s10R, s10I, s01R, s01I, s11R, s11I, t00R, t00I, t10R, t10I, t01R, t01I, t11R, t11I;
	let a0R, a0I, a1R, a1I, b0R, b0I, b1R, b1I, uR, uI, vR, vI;
	let pa0, pa1, pb0, pb1, qa0, qa1, qb0, qb1, pak, pbk, pc, i, j, l, ii;
	const ar = sa2, ak = sa1, br = sb2, bk = sb1;

	const nb = N - ( N % 2 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			qa0 = oA + ( j * ar ); qa1 = qa0 + ar; qb0 = oB + ( j * br ); qb1 = qb0 + br;
			for ( i = 0; i + 2 <= j; i += 2 ) {
				s00R = 0.0; s00I = 0.0; s10R = 0.0; s10I = 0.0; s01R = 0.0; s01I = 0.0; s11R = 0.0; s11I = 0.0;
				t00R = 0.0; t00I = 0.0; t10R = 0.0; t10I = 0.0; t01R = 0.0; t01I = 0.0; t11R = 0.0; t11I = 0.0;
				pa0 = oA + ( i * ar ); pa1 = pa0 + ar; pb0 = oB + ( i * br ); pb1 = pb0 + br;
				for ( l = 0; l < K; l++ ) {
					pak = l * ak; pbk = l * bk;
					a0R = Av[ pa0 + pak ]; a0I = -Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = -Av[ pa1 + pak + 1 ];
					b0R = Bv[ pb0 + pbk ]; b0I = -Bv[ pb0 + pbk + 1 ]; b1R = Bv[ pb1 + pbk ]; b1I = -Bv[ pb1 + pbk + 1 ];
					uR = Bv[ qb0 + pbk ]; uI = Bv[ qb0 + pbk + 1 ]; vR = Av[ qa0 + pak ]; vI = Av[ qa0 + pak + 1 ];
					s00R += ( a0R * uR ) - ( a0I * uI ); s00I += ( a0R * uI ) + ( a0I * uR ); t00R += ( b0R * vR ) - ( b0I * vI ); t00I += ( b0R * vI ) + ( b0I * vR );
					s10R += ( a1R * uR ) - ( a1I * uI ); s10I += ( a1R * uI ) + ( a1I * uR ); t10R += ( b1R * vR ) - ( b1I * vI ); t10I += ( b1R * vI ) + ( b1I * vR );
					uR = Bv[ qb1 + pbk ]; uI = Bv[ qb1 + pbk + 1 ]; vR = Av[ qa1 + pak ]; vI = Av[ qa1 + pak + 1 ];
					s01R += ( a0R * uR ) - ( a0I * uI ); s01I += ( a0R * uI ) + ( a0I * uR ); t01R += ( b0R * vR ) - ( b0I * vI ); t01I += ( b0R * vI ) + ( b0I * vR );
					s11R += ( a1R * uR ) - ( a1I * uI ); s11I += ( a1R * uI ) + ( a1I * uR ); t11R += ( b1R * vR ) - ( b1I * vI ); t11I += ( b1R * vI ) + ( b1I * vR );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				store( pc, s00R, s00I, t00R, t00I );
				store( pc + sc1, s10R, s10I, t10R, t10I );
				store( pc + sc2, s01R, s01I, t01R, t01I );
				store( pc + sc1 + sc2, s11R, s11I, t11R, t11I );
			}
			for ( ii = i; ii < j + 1; ii++ ) {
				cell( ii, j );
			}
			for ( ii = i; ii < j + 2; ii++ ) {
				cell( ii, j + 1 );
			}
		}
		for ( j = nb; j < N; j++ ) {
			for ( ii = 0; ii <= j; ii++ ) {
				cell( ii, j );
			}
		}
		return;
	}
	for ( j = 0; j < nb; j += 2 ) {
		qa0 = oA + ( j * ar ); qa1 = qa0 + ar; qb0 = oB + ( j * br ); qb1 = qb0 + br;
		cell( j, j );
		cell( j + 1, j );
		cell( j + 1, j + 1 );
		for ( i = j + 2; i + 2 <= N; i += 2 ) {
			s00R = 0.0; s00I = 0.0; s10R = 0.0; s10I = 0.0; s01R = 0.0; s01I = 0.0; s11R = 0.0; s11I = 0.0;
			t00R = 0.0; t00I = 0.0; t10R = 0.0; t10I = 0.0; t01R = 0.0; t01I = 0.0; t11R = 0.0; t11I = 0.0;
			pa0 = oA + ( i * ar ); pa1 = pa0 + ar; pb0 = oB + ( i * br ); pb1 = pb0 + br;
			for ( l = 0; l < K; l++ ) {
				pak = l * ak; pbk = l * bk;
				a0R = Av[ pa0 + pak ]; a0I = -Av[ pa0 + pak + 1 ]; a1R = Av[ pa1 + pak ]; a1I = -Av[ pa1 + pak + 1 ];
				b0R = Bv[ pb0 + pbk ]; b0I = -Bv[ pb0 + pbk + 1 ]; b1R = Bv[ pb1 + pbk ]; b1I = -Bv[ pb1 + pbk + 1 ];
				uR = Bv[ qb0 + pbk ]; uI = Bv[ qb0 + pbk + 1 ]; vR = Av[ qa0 + pak ]; vI = Av[ qa0 + pak + 1 ];
				s00R += ( a0R * uR ) - ( a0I * uI ); s00I += ( a0R * uI ) + ( a0I * uR ); t00R += ( b0R * vR ) - ( b0I * vI ); t00I += ( b0R * vI ) + ( b0I * vR );
				s10R += ( a1R * uR ) - ( a1I * uI ); s10I += ( a1R * uI ) + ( a1I * uR ); t10R += ( b1R * vR ) - ( b1I * vI ); t10I += ( b1R * vI ) + ( b1I * vR );
				uR = Bv[ qb1 + pbk ]; uI = Bv[ qb1 + pbk + 1 ]; vR = Av[ qa1 + pak ]; vI = Av[ qa1 + pak + 1 ];
				s01R += ( a0R * uR ) - ( a0I * uI ); s01I += ( a0R * uI ) + ( a0I * uR ); t01R += ( b0R * vR ) - ( b0I * vI ); t01I += ( b0R * vI ) + ( b0I * vR );
				s11R += ( a1R * uR ) - ( a1I * uI ); s11I += ( a1R * uI ) + ( a1I * uR ); t11R += ( b1R * vR ) - ( b1I * vI ); t11I += ( b1R * vI ) + ( b1I * vR );
			}
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			store( pc, s00R, s00I, t00R, t00I );
			store( pc + sc1, s10R, s10I, t10R, t10I );
			store( pc + sc2, s01R, s01I, t01R, t01I );
			store( pc + sc1 + sc2, s11R, s11I, t11R, t11I );
		}
		for ( ii = i; ii < N; ii++ ) {
			cell( ii, j );
		}
		for ( ii = i; ii < N; ii++ ) {
			cell( ii, j + 1 );
		}
	}
	for ( j = nb; j < N; j++ ) {
		for ( ii = j; ii < N; ii++ ) {
			cell( ii, j );
		}
	}

	function store( q, s1R, s1I, s2R, s2I ) {
		const q1R = ( alphaR * s1R ) - ( alphaI * s1I ), q1I = ( alphaR * s1I ) + ( alphaI * s1R );
		const q2R = ( alphaR * s2R ) - ( ( -alphaI ) * s2I ), q2I = ( alphaR * s2I ) + ( ( -alphaI ) * s2R );
		if ( beta === 0.0 ) {
			Cv[ q ] = q1R + q2R;
			Cv[ q + 1 ] = q1I + q2I;
		} else {
			const x = Cv[ q ], y = Cv[ q + 1 ];
			Cv[ q ] = ( mixed.rmulRe( beta, x, y ) + q1R ) + q2R;
			Cv[ q + 1 ] = ( mixed.rmulIm( beta, x, y ) + q1I ) + q2I;
		}
	}

	function cell( ii, jj ) {
		let s1R = 0.0, s1I = 0.0, s2R = 0.0, s2I = 0.0;
		const pAi = oA + ( ii * ar ), pBi = oB + ( ii * br ), pAj = oA + ( jj * ar ), pBj = oB + ( jj * br );
		for ( let m = 0; m < K; m++ ) {
			const ka = m * ak, kb = m * bk;
			const xr = Av[ pAi + ka ], xi = -Av[ pAi + ka + 1 ], yr = Bv[ pBj + kb ], yi = Bv[ pBj + kb + 1 ];
			const zr = Bv[ pBi + kb ], zi = -Bv[ pBi + kb + 1 ], wr = Av[ pAj + ka ], wi = Av[ pAj + ka + 1 ];
			s1R += ( xr * yr ) - ( xi * yi ); s1I += ( xr * yi ) + ( xi * yr );
			s2R += ( zr * wr ) - ( zi * wi ); s2I += ( zr * wi ) + ( zi * wr );
		}
		const q = oC + ( ii * sc1 ) + ( jj * sc2 );
		if ( ii === jj ) {
			const q1R = ( alphaR * s1R ) - ( alphaI * s1I );
			const q2R = ( alphaR * s2R ) - ( ( -alphaI ) * s2I );
			Cv[ q ] = ( beta === 0.0 ) ? q1R + q2R : ( beta * Cv[ q ] ) + ( q1R + q2R );
			Cv[ q + 1 ] = 0.0;
		} else {
			store( q, s1R, s1I, s2R, s2I );
		}
	}
}

export default function zher2k( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let temp1R, temp1I, temp2R, temp2I, ajR, ajI, bjR, bjI, aiR, aiI, biR, biI;
	let ic, ia, ib, i, j, l, tR, tI;

	const upper = ( uplo === 'upper' );
	const nota = ( trans === 'no-transpose' );

	const alphaR = real( alpha );
	const alphaI = imag( alpha );

	if ( N === 0 || ( ( ( alphaR === 0.0 && alphaI === 0.0 ) || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const Bv = reinterpret( B, 0 );
	const oB = offsetB * 2;
	const Cv = reinterpret( C, 0 );
	const oC = offsetC * 2;

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;

	// No multiply (alpha==0 or K==0, and beta!=1): scale the stored triangle by
	// beta, forcing the diagonal real (imag=0). Reference DBLE semantics.
	if ( ( alphaR === 0.0 && alphaI === 0.0 ) || ( nota && K === 0 ) ) {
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

	if ( !nota ) {
		ctrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC );
		return C;
	}
	notrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC );
	return C;
}
