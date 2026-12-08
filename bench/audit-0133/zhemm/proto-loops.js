// Prototype: a 2x2 complex register-tiled zhemm that keeps the reference's
// per-element order on every branch (ticket 0133 audit). Same structure as
// ../dsymm/proto.js, with complex 2x2 tiles (the settled complex geometry).
//
// With H the full Hermitian matrix (H(r,l) = A(r,l) where stored, else
// conj(A(l,r)); H(r,r) = DBLE(A(r,r))), the reference computes, per element:
// - side = 'left', upper: t = sum_{k<i} B(k,j)*H(i,k) (from zero, ascending);
//       c = BETA*C + (ALPHA*B(i,j))*DBLE(A(i,i)) + ALPHA*t  (no BETA*C if BETA = 0);
//       then c = c + (ALPHA*B(l,j))*H(i,l) for l = i+1..M ascending.
//   lower: t over k = i+1..M ascending; axpy over l = i-1 down to 1.
// - side = 'right': c = BETA*C + (ALPHA*DBLE(A(j,j)))*B(i,j); then
//       c = c + (ALPHA*H(k,j))*B(i,k) for k = 1..j-1, then k = j+1..N.
// The two real-times-complex products go through lib/mixed.js (CONVENTIONS C6).

/* eslint-disable max-len, max-params, max-statements, max-depth */

import { reinterpret, real, imag } from '../../../lib/util.js';
import mixed from '../../../lib/mixed.js';

const NC = 64;
let PS = new Float64Array( 2 * 2 * 256 ); // two packed rows of H (complex)
let PX = new Float64Array( 2 * 256 * NC ); // side 'left': alpha*B, one column panel, 2-column tiles interleaved
const T = new Float64Array( 8 ); // dot-part accumulators, [ (s*2+x)*2 + re/im ]
const U = new Float64Array( 8 ); // element accumulators

// T(s,x) += X(l,x) * S(s,l) (complex), l = l0, l0+step, ... (n terms).
// S(s,l) at S[so + s*ld + 2*l]; X(l,x) at X[px + l*sx1 + x*sx2] (doubles).
function acc( T, S, so, ld, X, px, sx1, sx2, l0, n, step ) {
	let t00R, t00I, t01R, t01I, t10R, t10I, t11R, t11I;
	let a0R, a0I, a1R, a1I, b0R, b0I, b1R, b1I, q, l, x, y;
	if ( n <= 0 ) {
		return;
	}
	t00R = T[ 0 ]; t00I = T[ 1 ]; t01R = T[ 2 ]; t01I = T[ 3 ];
	t10R = T[ 4 ]; t10I = T[ 5 ]; t11R = T[ 6 ]; t11I = T[ 7 ];
	const s1 = so + ld;
	l = l0;
	for ( q = 0; q < n; q++ ) {
		x = px + ( l * sx1 );
		y = 2 * l;
		b0R = X[ x ]; b0I = X[ x + 1 ]; b1R = X[ x + sx2 ]; b1I = X[ x + sx2 + 1 ];
		a0R = S[ so + y ]; a0I = S[ so + y + 1 ]; a1R = S[ s1 + y ]; a1I = S[ s1 + y + 1 ];
		t00R += ( b0R * a0R ) - ( b0I * a0I ); t00I += ( b0R * a0I ) + ( b0I * a0R );
		t01R += ( b1R * a0R ) - ( b1I * a0I ); t01I += ( b1R * a0I ) + ( b1I * a0R );
		t10R += ( b0R * a1R ) - ( b0I * a1I ); t10I += ( b0R * a1I ) + ( b0I * a1R );
		t11R += ( b1R * a1R ) - ( b1I * a1I ); t11I += ( b1R * a1I ) + ( b1I * a1R );
		l += step;
	}
	T[ 0 ] = t00R; T[ 1 ] = t00I; T[ 2 ] = t01R; T[ 3 ] = t01I;
	T[ 4 ] = t10R; T[ 5 ] = t10I; T[ 6 ] = t11R; T[ 7 ] = t11I;
}

// Row R of H into PS[dst..): the diagonal as ( DBLE(A(R,R)), 0 ) (callers that use it recompute it).
function packRow( Av, sa1, sa2, oa, upper, R, K, dst ) {
	let p, l, hR, hI, q;
	q = dst;
	for ( l = 0; l < K; l++, q += 2 ) {
		if ( l === R ) {
			PS[ q ] = Av[ oa + ( R * sa1 ) + ( R * sa2 ) ];
			PS[ q + 1 ] = 0.0;
			continue;
		}
		if ( ( l > R ) === upper ) {
			p = oa + ( R * sa1 ) + ( l * sa2 ); // stored at (R,l)
			hR = Av[ p ]; hI = Av[ p + 1 ];
		} else {
			p = oa + ( l * sa1 ) + ( R * sa2 ); // conj of (l,R)
			hR = Av[ p ]; hI = -Av[ p + 1 ];
		}
		PS[ q ] = hR;
		PS[ q + 1 ] = hI;
	}
}

// H(r,l) for edges:
function hR_( Av, sa1, sa2, oa, upper, r, l ) {
	return ( ( l >= r ) === upper ) ? Av[ oa + ( r * sa1 ) + ( l * sa2 ) ] : Av[ oa + ( l * sa1 ) + ( r * sa2 ) ];
}
function hI_( Av, sa1, sa2, oa, upper, r, l ) {
	return ( ( l > r ) === upper ) ? Av[ oa + ( r * sa1 ) + ( l * sa2 ) + 1 ] : -Av[ oa + ( l * sa1 ) + ( r * sa2 ) + 1 ];
}

function elemLeft( upper, M, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i, j ) {
	let tR, tI, cR, cI, xR, xI, hR, hI, pR, pI, k, l, p;
	const pb = ob + ( j * sb2 );
	tR = 0.0; tI = 0.0;
	const k0 = upper ? 0 : i + 1;
	const k1 = upper ? i : M;
	for ( k = k0; k < k1; k++ ) {
		p = pb + ( k * sb1 ); xR = Bv[ p ]; xI = Bv[ p + 1 ];
		hR = hR_( Av, sa1, sa2, oa, upper, i, k ); hI = hI_( Av, sa1, sa2, oa, upper, i, k );
		tR += ( xR * hR ) - ( xI * hI ); tI += ( xR * hI ) + ( xI * hR );
	}
	p = pb + ( i * sb1 ); xR = Bv[ p ]; xI = Bv[ p + 1 ];
	pR = ( aR * xR ) - ( aI * xI ); pI = ( aR * xI ) + ( aI * xR ); // TEMP1
	const d = Av[ oa + ( i * sa1 ) + ( i * sa2 ) ];
	const dR = mixed.rmulRe( d, pR, pI );
	const dI = mixed.rmulIm( d, pR, pI );
	const uR = ( aR * tR ) - ( aI * tI );
	const uI = ( aR * tI ) + ( aI * tR );
	const pc = oc + ( i * sc1 ) + ( j * sc2 );
	if ( bR === 0.0 && bI === 0.0 ) {
		cR = dR + uR; cI = dI + uI;
	} else {
		xR = Cv[ pc ]; xI = Cv[ pc + 1 ];
		cR = ( ( ( bR * xR ) - ( bI * xI ) ) + dR ) + uR;
		cI = ( ( ( bR * xI ) + ( bI * xR ) ) + dI ) + uI;
	}
	for ( l = upper ? i + 1 : i - 1; upper ? l < M : l >= 0; l += upper ? 1 : -1 ) {
		p = pb + ( l * sb1 ); xR = Bv[ p ]; xI = Bv[ p + 1 ];
		pR = ( aR * xR ) - ( aI * xI ); pI = ( aR * xI ) + ( aI * xR );
		hR = hR_( Av, sa1, sa2, oa, upper, i, l ); hI = hI_( Av, sa1, sa2, oa, upper, i, l );
		cR += ( pR * hR ) - ( pI * hI ); cI += ( pR * hI ) + ( pI * hR );
	}
	Cv[ pc ] = cR; Cv[ pc + 1 ] = cI;
}

function elemRight( upper, N, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i, j ) {
	let cR, cI, xR, xI, hR, hI, pR, pI, k, p;
	const pb = ob + ( i * sb1 );
	const pc = oc + ( i * sc1 ) + ( j * sc2 );
	const d = Av[ oa + ( j * sa1 ) + ( j * sa2 ) ];
	pR = mixed.rmulRe( d, aR, aI ); pI = mixed.rmulIm( d, aR, aI ); // TEMP1 = ALPHA*DBLE(A(J,J))
	p = pb + ( j * sb2 ); xR = Bv[ p ]; xI = Bv[ p + 1 ];
	const vR = ( pR * xR ) - ( pI * xI );
	const vI = ( pR * xI ) + ( pI * xR );
	if ( bR === 0.0 && bI === 0.0 ) {
		cR = vR; cI = vI;
	} else {
		cR = ( ( bR * Cv[ pc ] ) - ( bI * Cv[ pc + 1 ] ) ) + vR;
		cI = ( ( bR * Cv[ pc + 1 ] ) + ( bI * Cv[ pc ] ) ) + vI;
	}
	for ( k = 0; k < N; k++ ) {
		if ( k === j ) continue;
		hR = hR_( Av, sa1, sa2, oa, upper, k, j ); hI = hI_( Av, sa1, sa2, oa, upper, k, j );
		pR = ( aR * hR ) - ( aI * hI ); pI = ( aR * hI ) + ( aI * hR );
		p = pb + ( k * sb2 ); xR = Bv[ p ]; xI = Bv[ p + 1 ];
		cR += ( pR * xR ) - ( pI * xI ); cI += ( pR * xI ) + ( pI * xR );
	}
	Cv[ pc ] = cR; Cv[ pc + 1 ] = cI;
}

function left( upper, M, N, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc ) {
	let jc, jcEnd, nb, i, j, jt, r, x, l, q, px, pc, R, k, vR, vI, xR, xI, sR, sI, tR, tI;
	const bZero = ( bR === 0.0 && bI === 0.0 );
	const mb = M - ( M % 2 );
	const ld = 2 * M;
	if ( PS.length < 2 * ld ) PS = new Float64Array( 2 * ld );
	if ( PX.length < NC * ld ) PX = new Float64Array( NC * ld );
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = ( jc + NC > N ) ? N : jc + NC;
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 2 ) );
		// TEMP1 = alpha*B(l, j+x) at PX[jt*2*ld + 4*l + 2*x]:
		for ( j = jc, jt = 0; j < nb; j += 2, jt++ ) {
			for ( x = 0; x < 2; x++ ) {
				px = ob + ( ( j + x ) * sb2 );
				for ( l = 0, q = ( jt * 2 * ld ) + ( 2 * x ); l < M; l++, q += 4 ) {
					xR = Bv[ px + ( l * sb1 ) ]; xI = Bv[ px + ( l * sb1 ) + 1 ];
					PX[ q ] = ( aR * xR ) - ( aI * xI );
					PX[ q + 1 ] = ( aR * xI ) + ( aI * xR );
				}
			}
		}
		for ( i = 0; i < mb; i += 2 ) {
			packRow( Av, sa1, sa2, oa, upper, i, M, 0 );
			packRow( Av, sa1, sa2, oa, upper, i + 1, M, ld );
			for ( j = jc, jt = 0; j < nb; j += 2, jt++ ) {
				const pxa = jt * 2 * ld;
				const pbj = ob + ( j * sb2 );
				T.fill( 0.0 );
				if ( upper ) {
					acc( T, PS, 0, ld, Bv, pbj, sb1, sb2, 0, i, 1 ); // k < i
					for ( x = 0; x < 2; x++ ) { // row 1, k = i
						q = pbj + ( i * sb1 ) + ( x * sb2 ); xR = Bv[ q ]; xI = Bv[ q + 1 ];
						sR = PS[ ld + ( 2 * i ) ]; sI = PS[ ld + ( 2 * i ) + 1 ];
						T[ 4 + ( 2 * x ) ] += ( xR * sR ) - ( xI * sI ); T[ 5 + ( 2 * x ) ] += ( xR * sI ) + ( xI * sR );
					}
				} else {
					for ( x = 0; x < 2; x++ ) { // row 0, k = i+1
						q = pbj + ( ( i + 1 ) * sb1 ) + ( x * sb2 ); xR = Bv[ q ]; xI = Bv[ q + 1 ];
						sR = PS[ 2 * ( i + 1 ) ]; sI = PS[ ( 2 * ( i + 1 ) ) + 1 ];
						T[ 2 * x ] += ( xR * sR ) - ( xI * sI ); T[ ( 2 * x ) + 1 ] += ( xR * sI ) + ( xI * sR );
					}
					acc( T, PS, 0, ld, Bv, pbj, sb1, sb2, i + 2, M - i - 2, 1 ); // k >= i+2
				}
				// Combine:
				for ( r = 0; r < 2; r++ ) {
					R = i + r;
					const d = PS[ ( r * ld ) + ( 2 * R ) ]; // DBLE(A(R,R)), packed as rmul(d, 1, 0) — recompute from A:
					const dd = Av[ oa + ( R * sa1 ) + ( R * sa2 ) ];
					for ( x = 0; x < 2; x++ ) {
						q = pxa + ( 4 * R ) + ( 2 * x );
						vR = mixed.rmulRe( dd, PX[ q ], PX[ q + 1 ] );
						vI = mixed.rmulIm( dd, PX[ q ], PX[ q + 1 ] );
						k = 2 * ( ( r * 2 ) + x );
						tR = ( aR * T[ k ] ) - ( aI * T[ k + 1 ] );
						tI = ( aR * T[ k + 1 ] ) + ( aI * T[ k ] );
						pc = oc + ( R * sc1 ) + ( ( j + x ) * sc2 );
						if ( bZero ) {
							U[ k ] = vR + tR; U[ k + 1 ] = vI + tI;
						} else {
							xR = Cv[ pc ]; xI = Cv[ pc + 1 ];
							U[ k ] = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR;
							U[ k + 1 ] = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
						}
					}
					void d;
				}
				if ( upper ) {
					for ( x = 0; x < 2; x++ ) { // row 0, l = i+1
						q = pxa + ( 4 * ( i + 1 ) ) + ( 2 * x ); xR = PX[ q ]; xI = PX[ q + 1 ];
						sR = PS[ 2 * ( i + 1 ) ]; sI = PS[ ( 2 * ( i + 1 ) ) + 1 ];
						U[ 2 * x ] += ( xR * sR ) - ( xI * sI ); U[ ( 2 * x ) + 1 ] += ( xR * sI ) + ( xI * sR );
					}
					acc( U, PS, 0, ld, PX, pxa, 4, 2, i + 2, M - i - 2, 1 ); // l >= i+2 ascending
				} else {
					for ( x = 0; x < 2; x++ ) { // row 1, l = i
						q = pxa + ( 4 * i ) + ( 2 * x ); xR = PX[ q ]; xI = PX[ q + 1 ];
						sR = PS[ ld + ( 2 * i ) ]; sI = PS[ ld + ( 2 * i ) + 1 ];
						U[ 4 + ( 2 * x ) ] += ( xR * sR ) - ( xI * sI ); U[ 5 + ( 2 * x ) ] += ( xR * sI ) + ( xI * sR );
					}
					acc( U, PS, 0, ld, PX, pxa, 4, 2, i - 1, i, -1 ); // l < i descending
				}
				for ( r = 0; r < 2; r++ ) for ( x = 0; x < 2; x++ ) {
					pc = oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 );
					k = 2 * ( ( r * 2 ) + x );
					Cv[ pc ] = U[ k ]; Cv[ pc + 1 ] = U[ k + 1 ];
				}
			}
			for ( j = nb; j < jcEnd; j++ ) for ( r = 0; r < 2; r++ ) elemLeft( upper, M, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i + r, j );
		}
		for ( i = mb; i < M; i++ ) for ( j = jc; j < jcEnd; j++ ) elemLeft( upper, M, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i, j );
	}
}

function right( upper, M, N, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc ) {
	let i, j, r, x, l, pc, q, k, vR, vI, pR, pI, xR, xI;
	const bZero = ( bR === 0.0 && bI === 0.0 );
	const mb = M - ( M % 2 );
	const nb = N - ( N % 2 );
	const ld = 2 * N;
	if ( PS.length < 2 * ld ) PS = new Float64Array( 2 * ld );
	for ( j = 0; j < nb; j += 2 ) {
		// TEMP1 = alpha*H(k, j+x) = alpha*conj(H(j+x, k)); pack row j+x of H, conjugated, times alpha:
		for ( x = 0; x < 2; x++ ) {
			packRow( Av, sa1, sa2, oa, upper, j + x, N, x * ld );
			for ( l = 0, q = x * ld; l < N; l++, q += 2 ) {
				if ( l === j + x ) {
					const d = Av[ oa + ( l * sa1 ) + ( l * sa2 ) ];
					PS[ q ] = mixed.rmulRe( d, aR, aI ); PS[ q + 1 ] = mixed.rmulIm( d, aR, aI );
				} else {
					xR = PS[ q ]; xI = -PS[ q + 1 ];
					PS[ q ] = ( aR * xR ) - ( aI * xI ); PS[ q + 1 ] = ( aR * xI ) + ( aI * xR );
				}
			}
		}
		for ( i = 0; i < mb; i += 2 ) {
			const pbi = ob + ( i * sb1 );
			// U[(x*2+r)] is C(i+r, j+x):
			for ( x = 0; x < 2; x++ ) {
				q = ( x * ld ) + ( 2 * ( j + x ) ); pR = PS[ q ]; pI = PS[ q + 1 ];
				for ( r = 0; r < 2; r++ ) {
					l = pbi + ( r * sb1 ) + ( ( j + x ) * sb2 ); xR = Bv[ l ]; xI = Bv[ l + 1 ];
					vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );
					k = 2 * ( ( x * 2 ) + r );
					pc = oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 );
					if ( bZero ) {
						U[ k ] = vR; U[ k + 1 ] = vI;
					} else {
						U[ k ] = ( ( bR * Cv[ pc ] ) - ( bI * Cv[ pc + 1 ] ) ) + vR;
						U[ k + 1 ] = ( ( bR * Cv[ pc + 1 ] ) + ( bI * Cv[ pc ] ) ) + vI;
					}
				}
			}
			acc( U, PS, 0, ld, Bv, pbi, sb2, sb1, 0, j, 1 ); // k < j
			for ( x = 0; x < 2; x++ ) { // k = the other column of the pair
				l = j + 1 - x;
				q = ( x * ld ) + ( 2 * l ); pR = PS[ q ]; pI = PS[ q + 1 ];
				for ( r = 0; r < 2; r++ ) {
					q = pbi + ( r * sb1 ) + ( l * sb2 ); xR = Bv[ q ]; xI = Bv[ q + 1 ];
					k = 2 * ( ( x * 2 ) + r );
					U[ k ] += ( pR * xR ) - ( pI * xI ); U[ k + 1 ] += ( pR * xI ) + ( pI * xR );
				}
			}
			acc( U, PS, 0, ld, Bv, pbi, sb2, sb1, j + 2, N - j - 2, 1 ); // k >= j+2
			for ( x = 0; x < 2; x++ ) for ( r = 0; r < 2; r++ ) {
				pc = oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 );
				k = 2 * ( ( x * 2 ) + r );
				Cv[ pc ] = U[ k ]; Cv[ pc + 1 ] = U[ k + 1 ];
			}
		}
		for ( i = mb; i < M; i++ ) for ( x = 0; x < 2; x++ ) elemRight( upper, N, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i, j + x );
	}
	for ( j = nb; j < N; j++ ) for ( i = 0; i < M; i++ ) elemRight( upper, N, aR, aI, Av, sa1, sa2, oa, Bv, sb1, sb2, ob, bR, bI, Cv, sc1, sc2, oc, i, j );
}

function zhemm( side, uplo, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let i, j, pc, cR, cI;
	const aR = real( alpha );
	const aI = imag( alpha );
	const bR = real( beta );
	const bI = imag( beta );
	if ( M === 0 || N === 0 || ( aR === 0.0 && aI === 0.0 && bR === 1.0 && bI === 0.0 ) ) {
		return C;
	}
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const oc = offsetC * 2;
	if ( aR === 0.0 && aI === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			pc = oc + ( j * sc2 );
			for ( i = 0; i < M; i++ ) {
				if ( bR === 0.0 && bI === 0.0 ) {
					Cv[ pc ] = 0.0; Cv[ pc + 1 ] = 0.0;
				} else {
					cR = Cv[ pc ]; cI = Cv[ pc + 1 ];
					Cv[ pc ] = ( bR * cR ) - ( bI * cI );
					Cv[ pc + 1 ] = ( bR * cI ) + ( bI * cR );
				}
				pc += sc1;
			}
		}
		return C;
	}
	const upper = ( uplo === 'upper' );
	const f = ( side === 'left' ) ? left : right;
	f( upper, M, N, aR, aI, Av, strideA1 * 2, strideA2 * 2, offsetA * 2, Bv, strideB1 * 2, strideB2 * 2, offsetB * 2, bR, bI, Cv, sc1, sc2, oc );
	return C;
}

export default zhemm;
