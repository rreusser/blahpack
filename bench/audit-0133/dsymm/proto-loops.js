// Prototype: a 4x4 register-tiled dsymm that keeps the reference's
// per-element order on every branch (ticket 0133 audit).
//
// Reference order for one element C(i,j):
// - side = 'left', upper:  t = sum_{k<i} B(k,j)*A(k,i) (from zero, k ascending);
//       c = BETA*C + (ALPHA*B(i,j))*A(i,i) + ALPHA*t   (no BETA*C when BETA = 0);
//       then c = c + (ALPHA*B(l,j))*A(i,l) for l = i+1..M ascending.
// - side = 'left', lower:  t over k = i+1..M ascending; the same combine;
//       then the axpy terms for l = i-1 down to 1.
// - side = 'right': c = BETA*C + (ALPHA*A(j,j))*B(i,j) (no BETA*C when BETA = 0);
//       then c = c + (ALPHA*A(k,j))*B(i,k) for k = 1..j-1, then k = j+1..N
//       (A(k,j) read from the stored triangle).
//
// So each element is: a dot part, a combine, and an axpy part, each over a
// contiguous range of the reduction index in a fixed direction. A 4x4 tile of
// C runs the off-diagonal part of each range through one register kernel
// (`acc`), and the 4x4 diagonal block of the reduction index (where the four
// rows of the tile switch from one part to the next) in scalar code. The
// symmetric operand is packed four rows at a time (full length, mirrored), as
// the shipped kernel does per K-panel; for side = 'left' alpha*B is packed per
// column panel, for side = 'right' alpha*A is packed (the reference's TEMP1).
// No K-panels: the dot part cannot carry its sum through C.

/* eslint-disable max-len, max-params, max-statements, max-depth */

const NC = 64;
let PS = new Float64Array( 4 * 256 ); // four packed rows of the symmetric operand
let PX = new Float64Array( 256 * NC ); // side 'left': alpha*B for one column panel, 4-column tiles interleaved
const T = new Float64Array( 16 ); // dot-part accumulators
const U = new Float64Array( 16 ); // element accumulators

// T[s*4+x] += X[px + l*sx1 + x*sx2] * S[so + s*ld + l], l = l0, l0+step, ... (n terms)
function acc( T, S, so, ld, X, px, sx1, sx2, l0, n, step ) {
	let t00, t01, t02, t03, t10, t11, t12, t13, t20, t21, t22, t23, t30, t31, t32, t33;
	let a0, a1, a2, a3, b0, b1, b2, b3, q, l, x;
	if ( n <= 0 ) {
		return;
	}
	t00 = T[ 0 ]; t01 = T[ 1 ]; t02 = T[ 2 ]; t03 = T[ 3 ];
	t10 = T[ 4 ]; t11 = T[ 5 ]; t12 = T[ 6 ]; t13 = T[ 7 ];
	t20 = T[ 8 ]; t21 = T[ 9 ]; t22 = T[ 10 ]; t23 = T[ 11 ];
	t30 = T[ 12 ]; t31 = T[ 13 ]; t32 = T[ 14 ]; t33 = T[ 15 ];
	const s1 = so + ld;
	const s2 = s1 + ld;
	const s3 = s2 + ld;
	l = l0;
	for ( q = 0; q < n; q++ ) {
		x = px + ( l * sx1 );
		b0 = X[ x ]; b1 = X[ x + sx2 ]; b2 = X[ x + ( 2 * sx2 ) ]; b3 = X[ x + ( 3 * sx2 ) ];
		a0 = S[ so + l ]; a1 = S[ s1 + l ]; a2 = S[ s2 + l ]; a3 = S[ s3 + l ];
		t00 += b0 * a0; t01 += b1 * a0; t02 += b2 * a0; t03 += b3 * a0;
		t10 += b0 * a1; t11 += b1 * a1; t12 += b2 * a1; t13 += b3 * a1;
		t20 += b0 * a2; t21 += b1 * a2; t22 += b2 * a2; t23 += b3 * a2;
		t30 += b0 * a3; t31 += b1 * a3; t32 += b2 * a3; t33 += b3 * a3;
		l += step;
	}
	T[ 0 ] = t00; T[ 1 ] = t01; T[ 2 ] = t02; T[ 3 ] = t03;
	T[ 4 ] = t10; T[ 5 ] = t11; T[ 6 ] = t12; T[ 7 ] = t13;
	T[ 8 ] = t20; T[ 9 ] = t21; T[ 10 ] = t22; T[ 11 ] = t23;
	T[ 12 ] = t30; T[ 13 ] = t31; T[ 14 ] = t32; T[ 15 ] = t33;
}

// Row R of the symmetric operand, scaled by s (1 or alpha), into PS[dst..dst+K):
function packRow( A, sa1, sa2, oa, upper, R, K, s, dst ) {
	let p, l;
	// Entries before the diagonal and from the diagonal on:
	if ( upper ) {
		p = oa + ( R * sa2 ); // A(l,R), l < R
		for ( l = 0; l < R; l++ ) { PS[ dst + l ] = s * A[ p ]; p += sa1; }
		p = oa + ( R * sa1 ) + ( R * sa2 ); // A(R,l), l >= R
		for ( l = R; l < K; l++ ) { PS[ dst + l ] = s * A[ p ]; p += sa2; }
	} else {
		p = oa + ( R * sa1 ); // A(R,l), l <= R
		for ( l = 0; l <= R; l++ ) { PS[ dst + l ] = s * A[ p ]; p += sa2; }
		p = oa + ( ( R + 1 ) * sa1 ) + ( R * sa2 ); // A(l,R), l > R
		for ( l = R + 1; l < K; l++ ) { PS[ dst + l ] = s * A[ p ]; p += sa1; }
	}
}

// One element, reference order (edges):
function elemLeft( upper, M, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i, j ) {
	let t, c, k, l;
	const pb = ob + ( j * sb2 );
	t = 0.0;
	if ( upper ) {
		for ( k = 0; k < i; k++ ) t += B[ pb + ( k * sb1 ) ] * A[ oa + ( k * sa1 ) + ( i * sa2 ) ];
	} else {
		for ( k = i + 1; k < M; k++ ) t += B[ pb + ( k * sb1 ) ] * A[ oa + ( k * sa1 ) + ( i * sa2 ) ];
	}
	const pc = oc + ( i * sc1 ) + ( j * sc2 );
	const d = ( alpha * B[ pb + ( i * sb1 ) ] ) * A[ oa + ( i * sa1 ) + ( i * sa2 ) ];
	c = ( beta === 0.0 ) ? d + ( alpha * t ) : ( ( beta * C[ pc ] ) + d ) + ( alpha * t );
	if ( upper ) {
		for ( l = i + 1; l < M; l++ ) c += ( alpha * B[ pb + ( l * sb1 ) ] ) * A[ oa + ( i * sa1 ) + ( l * sa2 ) ];
	} else {
		for ( l = i - 1; l >= 0; l-- ) c += ( alpha * B[ pb + ( l * sb1 ) ] ) * A[ oa + ( i * sa1 ) + ( l * sa2 ) ];
	}
	C[ pc ] = c;
}

function elemRight( upper, N, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i, j ) {
	let c, k;
	const pb = ob + ( i * sb1 );
	const pc = oc + ( i * sc1 ) + ( j * sc2 );
	const d = ( alpha * A[ oa + ( j * sa1 ) + ( j * sa2 ) ] ) * B[ pb + ( j * sb2 ) ];
	c = ( beta === 0.0 ) ? d : ( beta * C[ pc ] ) + d;
	for ( k = 0; k < j; k++ ) c += ( alpha * ( upper ? A[ oa + ( k * sa1 ) + ( j * sa2 ) ] : A[ oa + ( j * sa1 ) + ( k * sa2 ) ] ) ) * B[ pb + ( k * sb2 ) ];
	for ( k = j + 1; k < N; k++ ) c += ( alpha * ( upper ? A[ oa + ( j * sa1 ) + ( k * sa2 ) ] : A[ oa + ( k * sa1 ) + ( j * sa2 ) ] ) ) * B[ pb + ( k * sb2 ) ];
	C[ pc ] = c;
}

function left( upper, M, N, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc ) {
	let jc, jcEnd, nb, i, j, jt, r, x, l, q, px, pc, R, v;
	const mb = M - ( M % 4 );
	if ( PS.length < 4 * M ) PS = new Float64Array( 4 * M );
	if ( PX.length < NC * M ) PX = new Float64Array( NC * M );
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = ( jc + NC > N ) ? N : jc + NC;
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 4 ) );
		// alpha*B(l, j..j+3), tile jt at PX[jt*4*M + 4*l + x]:
		for ( j = jc, jt = 0; j < nb; j += 4, jt++ ) {
			for ( x = 0; x < 4; x++ ) {
				px = ob + ( ( j + x ) * sb2 );
				for ( l = 0, q = ( jt * 4 * M ) + x; l < M; l++, q += 4 ) PX[ q ] = alpha * B[ px + ( l * sb1 ) ];
			}
		}
		for ( i = 0; i < mb; i += 4 ) {
			for ( r = 0; r < 4; r++ ) packRow( A, sa1, sa2, oa, upper, i + r, M, 1.0, r * M );
			for ( j = jc, jt = 0; j < nb; j += 4, jt++ ) {
				const pxa = jt * 4 * M;
				const pbj = ob + ( j * sb2 );
				T.fill( 0.0 );
				// Dot part, T[r*4+x] = sum over k of B(k,j+x)*A(k,i+r):
				if ( upper ) {
					acc( T, PS, 0, M, B, pbj, sb1, sb2, 0, i, 1 ); // k < i
					for ( r = 1; r < 4; r++ ) for ( x = 0; x < 4; x++ ) for ( l = i; l < i + r; l++ ) T[ ( r * 4 ) + x ] += B[ pbj + ( l * sb1 ) + ( x * sb2 ) ] * PS[ ( r * M ) + l ];
				} else {
					for ( r = 0; r < 3; r++ ) for ( x = 0; x < 4; x++ ) for ( l = i + r + 1; l < i + 4; l++ ) T[ ( r * 4 ) + x ] += B[ pbj + ( l * sb1 ) + ( x * sb2 ) ] * PS[ ( r * M ) + l ];
					acc( T, PS, 0, M, B, pbj, sb1, sb2, i + 4, M - i - 4, 1 ); // k >= i+4
				}
				// Combine:
				for ( r = 0; r < 4; r++ ) {
					R = i + r;
					for ( x = 0; x < 4; x++ ) {
						v = PX[ pxa + ( 4 * R ) + x ] * PS[ ( r * M ) + R ];
						pc = oc + ( R * sc1 ) + ( ( j + x ) * sc2 );
						U[ ( r * 4 ) + x ] = ( beta === 0.0 ) ? v + ( alpha * T[ ( r * 4 ) + x ] ) : ( ( beta * C[ pc ] ) + v ) + ( alpha * T[ ( r * 4 ) + x ] );
					}
				}
				// Axpy part:
				if ( upper ) {
					for ( r = 0; r < 3; r++ ) for ( x = 0; x < 4; x++ ) for ( l = i + r + 1; l < i + 4; l++ ) U[ ( r * 4 ) + x ] += PX[ pxa + ( 4 * l ) + x ] * PS[ ( r * M ) + l ];
					acc( U, PS, 0, M, PX, pxa, 4, 1, i + 4, M - i - 4, 1 ); // l >= i+4 ascending
				} else {
					for ( r = 1; r < 4; r++ ) for ( x = 0; x < 4; x++ ) for ( l = i + r - 1; l >= i; l-- ) U[ ( r * 4 ) + x ] += PX[ pxa + ( 4 * l ) + x ] * PS[ ( r * M ) + l ];
					acc( U, PS, 0, M, PX, pxa, 4, 1, i - 1, i, -1 ); // l < i descending
				}
				for ( r = 0; r < 4; r++ ) for ( x = 0; x < 4; x++ ) C[ oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 ) ] = U[ ( r * 4 ) + x ];
			}
			for ( j = nb; j < jcEnd; j++ ) for ( r = 0; r < 4; r++ ) elemLeft( upper, M, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i + r, j );
		}
		for ( i = mb; i < M; i++ ) for ( j = jc; j < jcEnd; j++ ) elemLeft( upper, M, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i, j );
	}
}

function right( upper, M, N, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc ) {
	let i, j, r, x, l, pc, v;
	const mb = M - ( M % 4 );
	const nb = N - ( N % 4 );
	if ( PS.length < 4 * N ) PS = new Float64Array( 4 * N );
	for ( j = 0; j < nb; j += 4 ) {
		// TEMP1 = alpha*A(k, j+x) for all k, row x of PS:
		for ( x = 0; x < 4; x++ ) packRow( A, sa1, sa2, oa, upper, j + x, N, alpha, x * N );
		for ( i = 0; i < mb; i += 4 ) {
			const pbi = ob + ( i * sb1 );
			// U[x*4+r] is C(i+r, j+x):
			for ( x = 0; x < 4; x++ ) {
				for ( r = 0; r < 4; r++ ) {
					v = PS[ ( x * N ) + j + x ] * B[ pbi + ( r * sb1 ) + ( ( j + x ) * sb2 ) ];
					pc = oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 );
					U[ ( x * 4 ) + r ] = ( beta === 0.0 ) ? v : ( beta * C[ pc ] ) + v;
				}
			}
			acc( U, PS, 0, N, B, pbi, sb2, sb1, 0, j, 1 ); // k < j
			for ( x = 0; x < 4; x++ ) for ( r = 0; r < 4; r++ ) for ( l = j; l < j + 4; l++ ) if ( l !== j + x ) U[ ( x * 4 ) + r ] += PS[ ( x * N ) + l ] * B[ pbi + ( r * sb1 ) + ( l * sb2 ) ];
			acc( U, PS, 0, N, B, pbi, sb2, sb1, j + 4, N - j - 4, 1 ); // k >= j+4
			for ( x = 0; x < 4; x++ ) for ( r = 0; r < 4; r++ ) C[ oc + ( ( i + r ) * sc1 ) + ( ( j + x ) * sc2 ) ] = U[ ( x * 4 ) + r ];
		}
		for ( i = mb; i < M; i++ ) for ( x = 0; x < 4; x++ ) elemRight( upper, N, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i, j + x );
	}
	for ( j = nb; j < N; j++ ) for ( i = 0; i < M; i++ ) elemRight( upper, N, alpha, A, sa1, sa2, oa, B, sb1, sb2, ob, beta, C, sc1, sc2, oc, i, j );
}

function dsymm( side, uplo, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let i, j, pc;
	if ( M === 0 || N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return C;
	}
	if ( alpha === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			pc = offsetC + ( j * strideC2 );
			for ( i = 0; i < M; i++ ) {
				C[ pc ] = ( beta === 0.0 ) ? 0.0 : beta * C[ pc ];
				pc += strideC1;
			}
		}
		return C;
	}
	const upper = ( uplo === 'upper' );
	if ( side === 'left' ) {
		left( upper, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC );
	} else {
		right( upper, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC );
	}
	return C;
}

export default dsymm;
