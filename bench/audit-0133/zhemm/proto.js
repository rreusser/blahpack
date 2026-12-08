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

// Rows i..i+1 of C, column tiles j0..j1 (step 2); upper triangle, side = 'left'.
function leftUpperTiles( PS, ld, Bv, sb1, sb2, ob, PX, M, aR, aI, bR, bI, Cv, sc1, sc2, oc, i, j0, j1 ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I;
	let a0R, a0I, b0R, b0I, a1R, a1I, b1R, b1I;
	let pR, pI, dd, vR, vI, tR, tI, xR, xI, l, j, jt, pxa, pc, bx0, bx1;
	const bz = ( bR === 0.0 && bI === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	for ( j = j0, jt = 0; j < j1; j += 2, jt++ ) {
		pxa = jt * 4 * M;
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		bx0 = ob + ( ( j + 0 ) * sb2 );
		bx1 = ob + ( ( j + 1 ) * sb2 );
		c00R = 0.0; c00I = 0.0; c01R = 0.0; c01I = 0.0; c10R = 0.0; c10I = 0.0; c11R = 0.0; c11I = 0.0;
		for ( l = 0; l < i; l++ ) {
			b0R = Bv[ bx0 + ( l * sb1 ) ]; b0I = Bv[ bx0 + ( l * sb1 ) + 1 ];
			b1R = Bv[ bx1 + ( l * sb1 ) ]; b1I = Bv[ bx1 + ( l * sb1 ) + 1 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( b0R * a0R ) - ( b0I * a0I ); c00I += ( b0R * a0I ) + ( b0I * a0R );
			c01R += ( b1R * a0R ) - ( b1I * a0I ); c01I += ( b1R * a0I ) + ( b1I * a0R );
			c10R += ( b0R * a1R ) - ( b0I * a1I ); c10I += ( b0R * a1I ) + ( b0I * a1R );
			c11R += ( b1R * a1R ) - ( b1I * a1I ); c11I += ( b1R * a1I ) + ( b1I * a1R );
		}
		c10R += ( Bv[ bx0 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] ) - ( Bv[ bx0 + ( ( i + 0 ) * sb1 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ); c10I += ( Bv[ bx0 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ) + ( Bv[ bx0 + ( ( i + 0 ) * sb1 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] );
		c11R += ( Bv[ bx1 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] ) - ( Bv[ bx1 + ( ( i + 0 ) * sb1 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ); c11I += ( Bv[ bx1 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ) + ( Bv[ bx1 + ( ( i + 0 ) * sb1 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] );
		if ( bz ) {
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c00R ) - ( aI * c00I ); tI = ( aR * c00I ) + ( aI * c00R ); c00R = vR + tR; c00I = vI + tI;
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c01R ) - ( aI * c01I ); tI = ( aR * c01I ) + ( aI * c01R ); c01R = vR + tR; c01I = vI + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c10R ) - ( aI * c10I ); tI = ( aR * c10I ) + ( aI * c10R ); c10R = vR + tR; c10I = vI + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c11R ) - ( aI * c11I ); tI = ( aR * c11I ) + ( aI * c11R ); c11R = vR + tR; c11I = vI + tI;
		} else {
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c00R ) - ( aI * c00I ); tI = ( aR * c00I ) + ( aI * c00R ); xR = Cv[ pc + rs0 + cs0 ]; xI = Cv[ pc + rs0 + cs0 + 1 ]; c00R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c00I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c01R ) - ( aI * c01I ); tI = ( aR * c01I ) + ( aI * c01R ); xR = Cv[ pc + rs0 + cs1 ]; xI = Cv[ pc + rs0 + cs1 + 1 ]; c01R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c01I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c10R ) - ( aI * c10I ); tI = ( aR * c10I ) + ( aI * c10R ); xR = Cv[ pc + rs1 + cs0 ]; xI = Cv[ pc + rs1 + cs0 + 1 ]; c10R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c10I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c11R ) - ( aI * c11I ); tI = ( aR * c11I ) + ( aI * c11R ); xR = Cv[ pc + rs1 + cs1 ]; xI = Cv[ pc + rs1 + cs1 + 1 ]; c11R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c11I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
		}
		c00R += ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] ) - ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ); c00I += ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] );
		c01R += ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] ) - ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ); c01I += ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] );
		for ( l = i + 2; l < M; l++ ) {
			b0R = PX[ pxa + ( l * 4 ) + 0 ]; b0I = PX[ pxa + ( l * 4 ) + 1 ];
			b1R = PX[ pxa + ( l * 4 ) + 2 ]; b1I = PX[ pxa + ( l * 4 ) + 3 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( b0R * a0R ) - ( b0I * a0I ); c00I += ( b0R * a0I ) + ( b0I * a0R );
			c01R += ( b1R * a0R ) - ( b1I * a0I ); c01I += ( b1R * a0I ) + ( b1I * a0R );
			c10R += ( b0R * a1R ) - ( b0I * a1I ); c10I += ( b0R * a1I ) + ( b0I * a1R );
			c11R += ( b1R * a1R ) - ( b1I * a1I ); c11I += ( b1R * a1I ) + ( b1I * a1R );
		}
		Cv[ pc + rs0 + cs0 ] = c00R; Cv[ pc + rs0 + cs0 + 1 ] = c00I;
		Cv[ pc + rs0 + cs1 ] = c01R; Cv[ pc + rs0 + cs1 + 1 ] = c01I;
		Cv[ pc + rs1 + cs0 ] = c10R; Cv[ pc + rs1 + cs0 + 1 ] = c10I;
		Cv[ pc + rs1 + cs1 ] = c11R; Cv[ pc + rs1 + cs1 + 1 ] = c11I;
	}
}

// Rows i..i+1 of C, column tiles j0..j1 (step 2); lower triangle, side = 'left'.
function leftLowerTiles( PS, ld, Bv, sb1, sb2, ob, PX, M, aR, aI, bR, bI, Cv, sc1, sc2, oc, i, j0, j1 ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I;
	let a0R, a0I, b0R, b0I, a1R, a1I, b1R, b1I;
	let pR, pI, dd, vR, vI, tR, tI, xR, xI, l, j, jt, pxa, pc, bx0, bx1;
	const bz = ( bR === 0.0 && bI === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	for ( j = j0, jt = 0; j < j1; j += 2, jt++ ) {
		pxa = jt * 4 * M;
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		bx0 = ob + ( ( j + 0 ) * sb2 );
		bx1 = ob + ( ( j + 1 ) * sb2 );
		c00R = 0.0; c00I = 0.0; c01R = 0.0; c01I = 0.0; c10R = 0.0; c10I = 0.0; c11R = 0.0; c11I = 0.0;
		c00R += ( Bv[ bx0 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] ) - ( Bv[ bx0 + ( ( i + 1 ) * sb1 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ); c00I += ( Bv[ bx0 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ) + ( Bv[ bx0 + ( ( i + 1 ) * sb1 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] );
		c01R += ( Bv[ bx1 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] ) - ( Bv[ bx1 + ( ( i + 1 ) * sb1 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ); c01I += ( Bv[ bx1 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( 2 * ( i + 1 ) ) + 1 ] ) + ( Bv[ bx1 + ( ( i + 1 ) * sb1 ) + 1 ] * PS[ s0 + ( 2 * ( i + 1 ) ) ] );
		for ( l = i + 2; l < M; l++ ) {
			b0R = Bv[ bx0 + ( l * sb1 ) ]; b0I = Bv[ bx0 + ( l * sb1 ) + 1 ];
			b1R = Bv[ bx1 + ( l * sb1 ) ]; b1I = Bv[ bx1 + ( l * sb1 ) + 1 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( b0R * a0R ) - ( b0I * a0I ); c00I += ( b0R * a0I ) + ( b0I * a0R );
			c01R += ( b1R * a0R ) - ( b1I * a0I ); c01I += ( b1R * a0I ) + ( b1I * a0R );
			c10R += ( b0R * a1R ) - ( b0I * a1I ); c10I += ( b0R * a1I ) + ( b0I * a1R );
			c11R += ( b1R * a1R ) - ( b1I * a1I ); c11I += ( b1R * a1I ) + ( b1I * a1R );
		}
		if ( bz ) {
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c00R ) - ( aI * c00I ); tI = ( aR * c00I ) + ( aI * c00R ); c00R = vR + tR; c00I = vI + tI;
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c01R ) - ( aI * c01I ); tI = ( aR * c01I ) + ( aI * c01R ); c01R = vR + tR; c01I = vI + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c10R ) - ( aI * c10I ); tI = ( aR * c10I ) + ( aI * c10R ); c10R = vR + tR; c10I = vI + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c11R ) - ( aI * c11I ); tI = ( aR * c11I ) + ( aI * c11R ); c11R = vR + tR; c11I = vI + tI;
		} else {
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c00R ) - ( aI * c00I ); tI = ( aR * c00I ) + ( aI * c00R ); xR = Cv[ pc + rs0 + cs0 ]; xI = Cv[ pc + rs0 + cs0 + 1 ]; c00R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c00I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ]; dd = PS[ s0 + ( 2 * ( i + 0 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c01R ) - ( aI * c01I ); tI = ( aR * c01I ) + ( aI * c01R ); xR = Cv[ pc + rs0 + cs1 ]; xI = Cv[ pc + rs0 + cs1 + 1 ]; c01R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c01I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c10R ) - ( aI * c10I ); tI = ( aR * c10I ) + ( aI * c10R ); xR = Cv[ pc + rs1 + cs0 ]; xI = Cv[ pc + rs1 + cs0 + 1 ]; c10R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c10I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
			pR = PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ]; pI = PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ]; dd = PS[ s1 + ( 2 * ( i + 1 ) ) ]; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * c11R ) - ( aI * c11I ); tI = ( aR * c11I ) + ( aI * c11R ); xR = Cv[ pc + rs1 + cs1 ]; xI = Cv[ pc + rs1 + cs1 + 1 ]; c11R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; c11I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;
		}
		c10R += ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] ) - ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ); c10I += ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] );
		c11R += ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] ) - ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ); c11I += ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s1 + ( 2 * ( i + 0 ) ) + 1 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s1 + ( 2 * ( i + 0 ) ) ] );
		for ( l = i - 1; l >= 0; l-- ) {
			b0R = PX[ pxa + ( l * 4 ) + 0 ]; b0I = PX[ pxa + ( l * 4 ) + 1 ];
			b1R = PX[ pxa + ( l * 4 ) + 2 ]; b1I = PX[ pxa + ( l * 4 ) + 3 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( b0R * a0R ) - ( b0I * a0I ); c00I += ( b0R * a0I ) + ( b0I * a0R );
			c01R += ( b1R * a0R ) - ( b1I * a0I ); c01I += ( b1R * a0I ) + ( b1I * a0R );
			c10R += ( b0R * a1R ) - ( b0I * a1I ); c10I += ( b0R * a1I ) + ( b0I * a1R );
			c11R += ( b1R * a1R ) - ( b1I * a1I ); c11I += ( b1R * a1I ) + ( b1I * a1R );
		}
		Cv[ pc + rs0 + cs0 ] = c00R; Cv[ pc + rs0 + cs0 + 1 ] = c00I;
		Cv[ pc + rs0 + cs1 ] = c01R; Cv[ pc + rs0 + cs1 + 1 ] = c01I;
		Cv[ pc + rs1 + cs0 ] = c10R; Cv[ pc + rs1 + cs0 + 1 ] = c10I;
		Cv[ pc + rs1 + cs1 ] = c11R; Cv[ pc + rs1 + cs1 + 1 ] = c11I;
	}
}

// Column tile j..j+1 of C, row tiles 0..i1 (step 2); side = 'right'.
function rightTiles( PS, ld, Bv, sb1, sb2, ob, N, aR, aI, bR, bI, Cv, sc1, sc2, oc, j, i1 ) {
	let c00R, c00I, c01R, c01I, c10R, c10I, c11R, c11I;
	let a0R, a0I, b0R, b0I, a1R, a1I, b1R, b1I;
	let pR, pI, dd, vR, vI, tR, tI, xR, xI, l, i, pc, rb0, rb1;
	const bz = ( bR === 0.0 && bI === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	for ( i = 0; i < i1; i += 2 ) {
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		rb0 = ob + ( ( i + 0 ) * sb1 );
		rb1 = ob + ( ( i + 1 ) * sb1 );
		pR = PS[ s0 + ( 2 * ( j + 0 ) ) ]; pI = PS[ s0 + ( 2 * ( j + 0 ) ) + 1 ]; xR = Bv[ rb0 + ( ( j + 0 ) * sb2 ) ]; xI = Bv[ rb0 + ( ( j + 0 ) * sb2 ) + 1 ]; vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );
		if ( bz ) { c00R = vR; c00I = vI; } else { xR = Cv[ pc + rs0 + cs0 ]; xI = Cv[ pc + rs0 + cs0 + 1 ]; c00R = ( ( bR * xR ) - ( bI * xI ) ) + vR; c00I = ( ( bR * xI ) + ( bI * xR ) ) + vI; }
		pR = PS[ s1 + ( 2 * ( j + 1 ) ) ]; pI = PS[ s1 + ( 2 * ( j + 1 ) ) + 1 ]; xR = Bv[ rb0 + ( ( j + 1 ) * sb2 ) ]; xI = Bv[ rb0 + ( ( j + 1 ) * sb2 ) + 1 ]; vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );
		if ( bz ) { c01R = vR; c01I = vI; } else { xR = Cv[ pc + rs0 + cs1 ]; xI = Cv[ pc + rs0 + cs1 + 1 ]; c01R = ( ( bR * xR ) - ( bI * xI ) ) + vR; c01I = ( ( bR * xI ) + ( bI * xR ) ) + vI; }
		pR = PS[ s0 + ( 2 * ( j + 0 ) ) ]; pI = PS[ s0 + ( 2 * ( j + 0 ) ) + 1 ]; xR = Bv[ rb1 + ( ( j + 0 ) * sb2 ) ]; xI = Bv[ rb1 + ( ( j + 0 ) * sb2 ) + 1 ]; vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );
		if ( bz ) { c10R = vR; c10I = vI; } else { xR = Cv[ pc + rs1 + cs0 ]; xI = Cv[ pc + rs1 + cs0 + 1 ]; c10R = ( ( bR * xR ) - ( bI * xI ) ) + vR; c10I = ( ( bR * xI ) + ( bI * xR ) ) + vI; }
		pR = PS[ s1 + ( 2 * ( j + 1 ) ) ]; pI = PS[ s1 + ( 2 * ( j + 1 ) ) + 1 ]; xR = Bv[ rb1 + ( ( j + 1 ) * sb2 ) ]; xI = Bv[ rb1 + ( ( j + 1 ) * sb2 ) + 1 ]; vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );
		if ( bz ) { c11R = vR; c11I = vI; } else { xR = Cv[ pc + rs1 + cs1 ]; xI = Cv[ pc + rs1 + cs1 + 1 ]; c11R = ( ( bR * xR ) - ( bI * xI ) ) + vR; c11I = ( ( bR * xI ) + ( bI * xR ) ) + vI; }
		for ( l = 0; l < j; l++ ) {
			b0R = Bv[ rb0 + ( l * sb2 ) ]; b0I = Bv[ rb0 + ( l * sb2 ) + 1 ];
			b1R = Bv[ rb1 + ( l * sb2 ) ]; b1I = Bv[ rb1 + ( l * sb2 ) + 1 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
			c01R += ( a1R * b0R ) - ( a1I * b0I ); c01I += ( a1R * b0I ) + ( a1I * b0R );
			c10R += ( a0R * b1R ) - ( a0I * b1I ); c10I += ( a0R * b1I ) + ( a0I * b1R );
			c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
		}
		c00R += ( PS[ s0 + ( 2 * ( j + 1 ) ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ] ) - ( PS[ s0 + ( 2 * ( j + 1 ) ) + 1 ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) + 1 ] ); c00I += ( PS[ s0 + ( 2 * ( j + 1 ) ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) + 1 ] ) + ( PS[ s0 + ( 2 * ( j + 1 ) ) + 1 ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ] );
		c10R += ( PS[ s0 + ( 2 * ( j + 1 ) ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ] ) - ( PS[ s0 + ( 2 * ( j + 1 ) ) + 1 ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) + 1 ] ); c10I += ( PS[ s0 + ( 2 * ( j + 1 ) ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) + 1 ] ) + ( PS[ s0 + ( 2 * ( j + 1 ) ) + 1 ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ] );
		c01R += ( PS[ s1 + ( 2 * ( j + 0 ) ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ] ) - ( PS[ s1 + ( 2 * ( j + 0 ) ) + 1 ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) + 1 ] ); c01I += ( PS[ s1 + ( 2 * ( j + 0 ) ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) + 1 ] ) + ( PS[ s1 + ( 2 * ( j + 0 ) ) + 1 ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ] );
		c11R += ( PS[ s1 + ( 2 * ( j + 0 ) ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ] ) - ( PS[ s1 + ( 2 * ( j + 0 ) ) + 1 ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) + 1 ] ); c11I += ( PS[ s1 + ( 2 * ( j + 0 ) ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) + 1 ] ) + ( PS[ s1 + ( 2 * ( j + 0 ) ) + 1 ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ] );
		for ( l = j + 2; l < N; l++ ) {
			b0R = Bv[ rb0 + ( l * sb2 ) ]; b0I = Bv[ rb0 + ( l * sb2 ) + 1 ];
			b1R = Bv[ rb1 + ( l * sb2 ) ]; b1I = Bv[ rb1 + ( l * sb2 ) + 1 ];
			a0R = PS[ s0 + ( 2 * l ) ]; a0I = PS[ s0 + ( 2 * l ) + 1 ];
			a1R = PS[ s1 + ( 2 * l ) ]; a1I = PS[ s1 + ( 2 * l ) + 1 ];
			c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
			c01R += ( a1R * b0R ) - ( a1I * b0I ); c01I += ( a1R * b0I ) + ( a1I * b0R );
			c10R += ( a0R * b1R ) - ( a0I * b1I ); c10I += ( a0R * b1I ) + ( a0I * b1R );
			c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
		}
		Cv[ pc + rs0 + cs0 ] = c00R; Cv[ pc + rs0 + cs0 + 1 ] = c00I;
		Cv[ pc + rs0 + cs1 ] = c01R; Cv[ pc + rs0 + cs1 + 1 ] = c01I;
		Cv[ pc + rs1 + cs0 ] = c10R; Cv[ pc + rs1 + cs0 + 1 ] = c10I;
		Cv[ pc + rs1 + cs1 ] = c11R; Cv[ pc + rs1 + cs1 + 1 ] = c11I;
	}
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
			( upper ? leftUpperTiles : leftLowerTiles )( PS, ld, Bv, sb1, sb2, ob, PX, M, aR, aI, bR, bI, Cv, sc1, sc2, oc, i, jc, nb );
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
		rightTiles( PS, ld, Bv, sb1, sb2, ob, N, aR, aI, bR, bI, Cv, sc1, sc2, oc, j, mb );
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
