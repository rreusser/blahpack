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

// Rows i..i+3 of C, column tiles j0..j1 (step 4); upper triangle, side = 'left'.
function leftUpperTiles( PS, ld, Bv, sb1, sb2, ob, PX, M, alpha, beta, Cv, sc1, sc2, oc, i, j0, j1 ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, b0, a1, b1, a2, b2, a3, b3;
	let v, l, j, jt, pxa, pc, bx0, bx1, bx2, bx3;
	const bz = ( beta === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const s2 = 2 * ld;
	const s3 = 3 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const rs2 = 2 * sc1;
	const rs3 = 3 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	const cs2 = 2 * sc2;
	const cs3 = 3 * sc2;
	for ( j = j0, jt = 0; j < j1; j += 4, jt++ ) {
		pxa = jt * 4 * M;
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		bx0 = ob + ( ( j + 0 ) * sb2 );
		bx1 = ob + ( ( j + 1 ) * sb2 );
		bx2 = ob + ( ( j + 2 ) * sb2 );
		bx3 = ob + ( ( j + 3 ) * sb2 );
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0; c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0; c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0; c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		for ( l = 0; l < i; l++ ) {
			b0 = Bv[ bx0 + ( l * sb1 ) ];
			b1 = Bv[ bx1 + ( l * sb1 ) ];
			b2 = Bv[ bx2 + ( l * sb1 ) ];
			b3 = Bv[ bx3 + ( l * sb1 ) ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += b0 * a0;
			c01 += b1 * a0;
			c02 += b2 * a0;
			c03 += b3 * a0;
			c10 += b0 * a1;
			c11 += b1 * a1;
			c12 += b2 * a1;
			c13 += b3 * a1;
			c20 += b0 * a2;
			c21 += b1 * a2;
			c22 += b2 * a2;
			c23 += b3 * a2;
			c30 += b0 * a3;
			c31 += b1 * a3;
			c32 += b2 * a3;
			c33 += b3 * a3;
		}
		c10 += Bv[ bx0 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( i + 0 ) ];
		c11 += Bv[ bx1 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( i + 0 ) ];
		c12 += Bv[ bx2 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( i + 0 ) ];
		c13 += Bv[ bx3 + ( ( i + 0 ) * sb1 ) ] * PS[ s1 + ( i + 0 ) ];
		c20 += Bv[ bx0 + ( ( i + 0 ) * sb1 ) ] * PS[ s2 + ( i + 0 ) ];
		c21 += Bv[ bx1 + ( ( i + 0 ) * sb1 ) ] * PS[ s2 + ( i + 0 ) ];
		c22 += Bv[ bx2 + ( ( i + 0 ) * sb1 ) ] * PS[ s2 + ( i + 0 ) ];
		c23 += Bv[ bx3 + ( ( i + 0 ) * sb1 ) ] * PS[ s2 + ( i + 0 ) ];
		c20 += Bv[ bx0 + ( ( i + 1 ) * sb1 ) ] * PS[ s2 + ( i + 1 ) ];
		c21 += Bv[ bx1 + ( ( i + 1 ) * sb1 ) ] * PS[ s2 + ( i + 1 ) ];
		c22 += Bv[ bx2 + ( ( i + 1 ) * sb1 ) ] * PS[ s2 + ( i + 1 ) ];
		c23 += Bv[ bx3 + ( ( i + 1 ) * sb1 ) ] * PS[ s2 + ( i + 1 ) ];
		c30 += Bv[ bx0 + ( ( i + 0 ) * sb1 ) ] * PS[ s3 + ( i + 0 ) ];
		c31 += Bv[ bx1 + ( ( i + 0 ) * sb1 ) ] * PS[ s3 + ( i + 0 ) ];
		c32 += Bv[ bx2 + ( ( i + 0 ) * sb1 ) ] * PS[ s3 + ( i + 0 ) ];
		c33 += Bv[ bx3 + ( ( i + 0 ) * sb1 ) ] * PS[ s3 + ( i + 0 ) ];
		c30 += Bv[ bx0 + ( ( i + 1 ) * sb1 ) ] * PS[ s3 + ( i + 1 ) ];
		c31 += Bv[ bx1 + ( ( i + 1 ) * sb1 ) ] * PS[ s3 + ( i + 1 ) ];
		c32 += Bv[ bx2 + ( ( i + 1 ) * sb1 ) ] * PS[ s3 + ( i + 1 ) ];
		c33 += Bv[ bx3 + ( ( i + 1 ) * sb1 ) ] * PS[ s3 + ( i + 1 ) ];
		c30 += Bv[ bx0 + ( ( i + 2 ) * sb1 ) ] * PS[ s3 + ( i + 2 ) ];
		c31 += Bv[ bx1 + ( ( i + 2 ) * sb1 ) ] * PS[ s3 + ( i + 2 ) ];
		c32 += Bv[ bx2 + ( ( i + 2 ) * sb1 ) ] * PS[ s3 + ( i + 2 ) ];
		c33 += Bv[ bx3 + ( ( i + 2 ) * sb1 ) ] * PS[ s3 + ( i + 2 ) ];
		if ( bz ) {
			c00 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c00 );
			c01 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c01 );
			c02 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c02 );
			c03 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c03 );
			c10 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c10 );
			c11 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c11 );
			c12 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c12 );
			c13 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c13 );
			c20 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c20 );
			c21 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c21 );
			c22 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c22 );
			c23 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c23 );
			c30 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c30 );
			c31 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c31 );
			c32 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c32 );
			c33 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c33 );
		} else {
			c00 = ( ( beta * Cv[ pc + rs0 + cs0 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c00 );
			c01 = ( ( beta * Cv[ pc + rs0 + cs1 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c01 );
			c02 = ( ( beta * Cv[ pc + rs0 + cs2 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c02 );
			c03 = ( ( beta * Cv[ pc + rs0 + cs3 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c03 );
			c10 = ( ( beta * Cv[ pc + rs1 + cs0 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c10 );
			c11 = ( ( beta * Cv[ pc + rs1 + cs1 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c11 );
			c12 = ( ( beta * Cv[ pc + rs1 + cs2 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c12 );
			c13 = ( ( beta * Cv[ pc + rs1 + cs3 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c13 );
			c20 = ( ( beta * Cv[ pc + rs2 + cs0 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c20 );
			c21 = ( ( beta * Cv[ pc + rs2 + cs1 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c21 );
			c22 = ( ( beta * Cv[ pc + rs2 + cs2 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c22 );
			c23 = ( ( beta * Cv[ pc + rs2 + cs3 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c23 );
			c30 = ( ( beta * Cv[ pc + rs3 + cs0 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c30 );
			c31 = ( ( beta * Cv[ pc + rs3 + cs1 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c31 );
			c32 = ( ( beta * Cv[ pc + rs3 + cs2 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c32 );
			c33 = ( ( beta * Cv[ pc + rs3 + cs3 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c33 );
		}
		c00 += PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s0 + ( i + 1 ) ];
		c01 += PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s0 + ( i + 1 ) ];
		c02 += PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s0 + ( i + 1 ) ];
		c03 += PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s0 + ( i + 1 ) ];
		c00 += PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s0 + ( i + 2 ) ];
		c01 += PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s0 + ( i + 2 ) ];
		c02 += PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s0 + ( i + 2 ) ];
		c03 += PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s0 + ( i + 2 ) ];
		c00 += PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s0 + ( i + 3 ) ];
		c01 += PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s0 + ( i + 3 ) ];
		c02 += PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s0 + ( i + 3 ) ];
		c03 += PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s0 + ( i + 3 ) ];
		c10 += PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s1 + ( i + 2 ) ];
		c11 += PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s1 + ( i + 2 ) ];
		c12 += PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s1 + ( i + 2 ) ];
		c13 += PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s1 + ( i + 2 ) ];
		c10 += PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s1 + ( i + 3 ) ];
		c11 += PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s1 + ( i + 3 ) ];
		c12 += PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s1 + ( i + 3 ) ];
		c13 += PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s1 + ( i + 3 ) ];
		c20 += PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s2 + ( i + 3 ) ];
		c21 += PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s2 + ( i + 3 ) ];
		c22 += PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s2 + ( i + 3 ) ];
		c23 += PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s2 + ( i + 3 ) ];
		for ( l = i + 4; l < M; l++ ) {
			b0 = PX[ pxa + ( l * 4 ) + 0 ];
			b1 = PX[ pxa + ( l * 4 ) + 1 ];
			b2 = PX[ pxa + ( l * 4 ) + 2 ];
			b3 = PX[ pxa + ( l * 4 ) + 3 ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += b0 * a0;
			c01 += b1 * a0;
			c02 += b2 * a0;
			c03 += b3 * a0;
			c10 += b0 * a1;
			c11 += b1 * a1;
			c12 += b2 * a1;
			c13 += b3 * a1;
			c20 += b0 * a2;
			c21 += b1 * a2;
			c22 += b2 * a2;
			c23 += b3 * a2;
			c30 += b0 * a3;
			c31 += b1 * a3;
			c32 += b2 * a3;
			c33 += b3 * a3;
		}
		Cv[ pc + rs0 + cs0 ] = c00;
		Cv[ pc + rs0 + cs1 ] = c01;
		Cv[ pc + rs0 + cs2 ] = c02;
		Cv[ pc + rs0 + cs3 ] = c03;
		Cv[ pc + rs1 + cs0 ] = c10;
		Cv[ pc + rs1 + cs1 ] = c11;
		Cv[ pc + rs1 + cs2 ] = c12;
		Cv[ pc + rs1 + cs3 ] = c13;
		Cv[ pc + rs2 + cs0 ] = c20;
		Cv[ pc + rs2 + cs1 ] = c21;
		Cv[ pc + rs2 + cs2 ] = c22;
		Cv[ pc + rs2 + cs3 ] = c23;
		Cv[ pc + rs3 + cs0 ] = c30;
		Cv[ pc + rs3 + cs1 ] = c31;
		Cv[ pc + rs3 + cs2 ] = c32;
		Cv[ pc + rs3 + cs3 ] = c33;
	}
}

// Rows i..i+3 of C, column tiles j0..j1 (step 4); lower triangle, side = 'left'.
function leftLowerTiles( PS, ld, Bv, sb1, sb2, ob, PX, M, alpha, beta, Cv, sc1, sc2, oc, i, j0, j1 ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, b0, a1, b1, a2, b2, a3, b3;
	let v, l, j, jt, pxa, pc, bx0, bx1, bx2, bx3;
	const bz = ( beta === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const s2 = 2 * ld;
	const s3 = 3 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const rs2 = 2 * sc1;
	const rs3 = 3 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	const cs2 = 2 * sc2;
	const cs3 = 3 * sc2;
	for ( j = j0, jt = 0; j < j1; j += 4, jt++ ) {
		pxa = jt * 4 * M;
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		bx0 = ob + ( ( j + 0 ) * sb2 );
		bx1 = ob + ( ( j + 1 ) * sb2 );
		bx2 = ob + ( ( j + 2 ) * sb2 );
		bx3 = ob + ( ( j + 3 ) * sb2 );
		c00 = 0.0; c01 = 0.0; c02 = 0.0; c03 = 0.0; c10 = 0.0; c11 = 0.0; c12 = 0.0; c13 = 0.0; c20 = 0.0; c21 = 0.0; c22 = 0.0; c23 = 0.0; c30 = 0.0; c31 = 0.0; c32 = 0.0; c33 = 0.0;
		c00 += Bv[ bx0 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( i + 1 ) ];
		c01 += Bv[ bx1 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( i + 1 ) ];
		c02 += Bv[ bx2 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( i + 1 ) ];
		c03 += Bv[ bx3 + ( ( i + 1 ) * sb1 ) ] * PS[ s0 + ( i + 1 ) ];
		c00 += Bv[ bx0 + ( ( i + 2 ) * sb1 ) ] * PS[ s0 + ( i + 2 ) ];
		c01 += Bv[ bx1 + ( ( i + 2 ) * sb1 ) ] * PS[ s0 + ( i + 2 ) ];
		c02 += Bv[ bx2 + ( ( i + 2 ) * sb1 ) ] * PS[ s0 + ( i + 2 ) ];
		c03 += Bv[ bx3 + ( ( i + 2 ) * sb1 ) ] * PS[ s0 + ( i + 2 ) ];
		c00 += Bv[ bx0 + ( ( i + 3 ) * sb1 ) ] * PS[ s0 + ( i + 3 ) ];
		c01 += Bv[ bx1 + ( ( i + 3 ) * sb1 ) ] * PS[ s0 + ( i + 3 ) ];
		c02 += Bv[ bx2 + ( ( i + 3 ) * sb1 ) ] * PS[ s0 + ( i + 3 ) ];
		c03 += Bv[ bx3 + ( ( i + 3 ) * sb1 ) ] * PS[ s0 + ( i + 3 ) ];
		c10 += Bv[ bx0 + ( ( i + 2 ) * sb1 ) ] * PS[ s1 + ( i + 2 ) ];
		c11 += Bv[ bx1 + ( ( i + 2 ) * sb1 ) ] * PS[ s1 + ( i + 2 ) ];
		c12 += Bv[ bx2 + ( ( i + 2 ) * sb1 ) ] * PS[ s1 + ( i + 2 ) ];
		c13 += Bv[ bx3 + ( ( i + 2 ) * sb1 ) ] * PS[ s1 + ( i + 2 ) ];
		c10 += Bv[ bx0 + ( ( i + 3 ) * sb1 ) ] * PS[ s1 + ( i + 3 ) ];
		c11 += Bv[ bx1 + ( ( i + 3 ) * sb1 ) ] * PS[ s1 + ( i + 3 ) ];
		c12 += Bv[ bx2 + ( ( i + 3 ) * sb1 ) ] * PS[ s1 + ( i + 3 ) ];
		c13 += Bv[ bx3 + ( ( i + 3 ) * sb1 ) ] * PS[ s1 + ( i + 3 ) ];
		c20 += Bv[ bx0 + ( ( i + 3 ) * sb1 ) ] * PS[ s2 + ( i + 3 ) ];
		c21 += Bv[ bx1 + ( ( i + 3 ) * sb1 ) ] * PS[ s2 + ( i + 3 ) ];
		c22 += Bv[ bx2 + ( ( i + 3 ) * sb1 ) ] * PS[ s2 + ( i + 3 ) ];
		c23 += Bv[ bx3 + ( ( i + 3 ) * sb1 ) ] * PS[ s2 + ( i + 3 ) ];
		for ( l = i + 4; l < M; l++ ) {
			b0 = Bv[ bx0 + ( l * sb1 ) ];
			b1 = Bv[ bx1 + ( l * sb1 ) ];
			b2 = Bv[ bx2 + ( l * sb1 ) ];
			b3 = Bv[ bx3 + ( l * sb1 ) ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += b0 * a0;
			c01 += b1 * a0;
			c02 += b2 * a0;
			c03 += b3 * a0;
			c10 += b0 * a1;
			c11 += b1 * a1;
			c12 += b2 * a1;
			c13 += b3 * a1;
			c20 += b0 * a2;
			c21 += b1 * a2;
			c22 += b2 * a2;
			c23 += b3 * a2;
			c30 += b0 * a3;
			c31 += b1 * a3;
			c32 += b2 * a3;
			c33 += b3 * a3;
		}
		if ( bz ) {
			c00 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c00 );
			c01 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c01 );
			c02 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c02 );
			c03 = ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s0 + ( i + 0 ) ] ) + ( alpha * c03 );
			c10 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c10 );
			c11 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c11 );
			c12 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c12 );
			c13 = ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s1 + ( i + 1 ) ] ) + ( alpha * c13 );
			c20 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c20 );
			c21 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c21 );
			c22 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c22 );
			c23 = ( PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s2 + ( i + 2 ) ] ) + ( alpha * c23 );
			c30 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c30 );
			c31 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c31 );
			c32 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c32 );
			c33 = ( PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s3 + ( i + 3 ) ] ) + ( alpha * c33 );
		} else {
			c00 = ( ( beta * Cv[ pc + rs0 + cs0 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c00 );
			c01 = ( ( beta * Cv[ pc + rs0 + cs1 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c01 );
			c02 = ( ( beta * Cv[ pc + rs0 + cs2 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c02 );
			c03 = ( ( beta * Cv[ pc + rs0 + cs3 ] ) + ( PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s0 + ( i + 0 ) ] ) ) + ( alpha * c03 );
			c10 = ( ( beta * Cv[ pc + rs1 + cs0 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c10 );
			c11 = ( ( beta * Cv[ pc + rs1 + cs1 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c11 );
			c12 = ( ( beta * Cv[ pc + rs1 + cs2 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c12 );
			c13 = ( ( beta * Cv[ pc + rs1 + cs3 ] ) + ( PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s1 + ( i + 1 ) ] ) ) + ( alpha * c13 );
			c20 = ( ( beta * Cv[ pc + rs2 + cs0 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c20 );
			c21 = ( ( beta * Cv[ pc + rs2 + cs1 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c21 );
			c22 = ( ( beta * Cv[ pc + rs2 + cs2 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c22 );
			c23 = ( ( beta * Cv[ pc + rs2 + cs3 ] ) + ( PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s2 + ( i + 2 ) ] ) ) + ( alpha * c23 );
			c30 = ( ( beta * Cv[ pc + rs3 + cs0 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 0 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c30 );
			c31 = ( ( beta * Cv[ pc + rs3 + cs1 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 1 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c31 );
			c32 = ( ( beta * Cv[ pc + rs3 + cs2 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 2 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c32 );
			c33 = ( ( beta * Cv[ pc + rs3 + cs3 ] ) + ( PX[ pxa + ( ( i + 3 ) * 4 ) + 3 ] * PS[ s3 + ( i + 3 ) ] ) ) + ( alpha * c33 );
		}
		c10 += PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s1 + ( i + 0 ) ];
		c11 += PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s1 + ( i + 0 ) ];
		c12 += PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s1 + ( i + 0 ) ];
		c13 += PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s1 + ( i + 0 ) ];
		c20 += PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s2 + ( i + 1 ) ];
		c21 += PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s2 + ( i + 1 ) ];
		c22 += PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s2 + ( i + 1 ) ];
		c23 += PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s2 + ( i + 1 ) ];
		c20 += PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s2 + ( i + 0 ) ];
		c21 += PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s2 + ( i + 0 ) ];
		c22 += PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s2 + ( i + 0 ) ];
		c23 += PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s2 + ( i + 0 ) ];
		c30 += PX[ pxa + ( ( i + 2 ) * 4 ) + 0 ] * PS[ s3 + ( i + 2 ) ];
		c31 += PX[ pxa + ( ( i + 2 ) * 4 ) + 1 ] * PS[ s3 + ( i + 2 ) ];
		c32 += PX[ pxa + ( ( i + 2 ) * 4 ) + 2 ] * PS[ s3 + ( i + 2 ) ];
		c33 += PX[ pxa + ( ( i + 2 ) * 4 ) + 3 ] * PS[ s3 + ( i + 2 ) ];
		c30 += PX[ pxa + ( ( i + 1 ) * 4 ) + 0 ] * PS[ s3 + ( i + 1 ) ];
		c31 += PX[ pxa + ( ( i + 1 ) * 4 ) + 1 ] * PS[ s3 + ( i + 1 ) ];
		c32 += PX[ pxa + ( ( i + 1 ) * 4 ) + 2 ] * PS[ s3 + ( i + 1 ) ];
		c33 += PX[ pxa + ( ( i + 1 ) * 4 ) + 3 ] * PS[ s3 + ( i + 1 ) ];
		c30 += PX[ pxa + ( ( i + 0 ) * 4 ) + 0 ] * PS[ s3 + ( i + 0 ) ];
		c31 += PX[ pxa + ( ( i + 0 ) * 4 ) + 1 ] * PS[ s3 + ( i + 0 ) ];
		c32 += PX[ pxa + ( ( i + 0 ) * 4 ) + 2 ] * PS[ s3 + ( i + 0 ) ];
		c33 += PX[ pxa + ( ( i + 0 ) * 4 ) + 3 ] * PS[ s3 + ( i + 0 ) ];
		for ( l = i - 1; l >= 0; l-- ) {
			b0 = PX[ pxa + ( l * 4 ) + 0 ];
			b1 = PX[ pxa + ( l * 4 ) + 1 ];
			b2 = PX[ pxa + ( l * 4 ) + 2 ];
			b3 = PX[ pxa + ( l * 4 ) + 3 ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += b0 * a0;
			c01 += b1 * a0;
			c02 += b2 * a0;
			c03 += b3 * a0;
			c10 += b0 * a1;
			c11 += b1 * a1;
			c12 += b2 * a1;
			c13 += b3 * a1;
			c20 += b0 * a2;
			c21 += b1 * a2;
			c22 += b2 * a2;
			c23 += b3 * a2;
			c30 += b0 * a3;
			c31 += b1 * a3;
			c32 += b2 * a3;
			c33 += b3 * a3;
		}
		Cv[ pc + rs0 + cs0 ] = c00;
		Cv[ pc + rs0 + cs1 ] = c01;
		Cv[ pc + rs0 + cs2 ] = c02;
		Cv[ pc + rs0 + cs3 ] = c03;
		Cv[ pc + rs1 + cs0 ] = c10;
		Cv[ pc + rs1 + cs1 ] = c11;
		Cv[ pc + rs1 + cs2 ] = c12;
		Cv[ pc + rs1 + cs3 ] = c13;
		Cv[ pc + rs2 + cs0 ] = c20;
		Cv[ pc + rs2 + cs1 ] = c21;
		Cv[ pc + rs2 + cs2 ] = c22;
		Cv[ pc + rs2 + cs3 ] = c23;
		Cv[ pc + rs3 + cs0 ] = c30;
		Cv[ pc + rs3 + cs1 ] = c31;
		Cv[ pc + rs3 + cs2 ] = c32;
		Cv[ pc + rs3 + cs3 ] = c33;
	}
}

// Column tile j..j+3 of C, row tiles 0..i1 (step 4); side = 'right'.
function rightTiles( PS, ld, Bv, sb1, sb2, ob, N, alpha, beta, Cv, sc1, sc2, oc, j, i1 ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31, c32, c33;
	let a0, b0, a1, b1, a2, b2, a3, b3;
	let v, l, i, pc, rb0, rb1, rb2, rb3;
	const bz = ( beta === 0.0 );
	const s0 = 0 * ld;
	const s1 = 1 * ld;
	const s2 = 2 * ld;
	const s3 = 3 * ld;
	const rs0 = 0 * sc1;
	const rs1 = 1 * sc1;
	const rs2 = 2 * sc1;
	const rs3 = 3 * sc1;
	const cs0 = 0 * sc2;
	const cs1 = 1 * sc2;
	const cs2 = 2 * sc2;
	const cs3 = 3 * sc2;
	for ( i = 0; i < i1; i += 4 ) {
		pc = oc + ( i * sc1 ) + ( j * sc2 );
		rb0 = ob + ( ( i + 0 ) * sb1 );
		rb1 = ob + ( ( i + 1 ) * sb1 );
		rb2 = ob + ( ( i + 2 ) * sb1 );
		rb3 = ob + ( ( i + 3 ) * sb1 );
		v = PS[ s0 + ( j + 0 ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ]; c00 = bz ? v : ( beta * Cv[ pc + rs0 + cs0 ] ) + v;
		v = PS[ s1 + ( j + 1 ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ]; c01 = bz ? v : ( beta * Cv[ pc + rs0 + cs1 ] ) + v;
		v = PS[ s2 + ( j + 2 ) ] * Bv[ rb0 + ( ( j + 2 ) * sb2 ) ]; c02 = bz ? v : ( beta * Cv[ pc + rs0 + cs2 ] ) + v;
		v = PS[ s3 + ( j + 3 ) ] * Bv[ rb0 + ( ( j + 3 ) * sb2 ) ]; c03 = bz ? v : ( beta * Cv[ pc + rs0 + cs3 ] ) + v;
		v = PS[ s0 + ( j + 0 ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ]; c10 = bz ? v : ( beta * Cv[ pc + rs1 + cs0 ] ) + v;
		v = PS[ s1 + ( j + 1 ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ]; c11 = bz ? v : ( beta * Cv[ pc + rs1 + cs1 ] ) + v;
		v = PS[ s2 + ( j + 2 ) ] * Bv[ rb1 + ( ( j + 2 ) * sb2 ) ]; c12 = bz ? v : ( beta * Cv[ pc + rs1 + cs2 ] ) + v;
		v = PS[ s3 + ( j + 3 ) ] * Bv[ rb1 + ( ( j + 3 ) * sb2 ) ]; c13 = bz ? v : ( beta * Cv[ pc + rs1 + cs3 ] ) + v;
		v = PS[ s0 + ( j + 0 ) ] * Bv[ rb2 + ( ( j + 0 ) * sb2 ) ]; c20 = bz ? v : ( beta * Cv[ pc + rs2 + cs0 ] ) + v;
		v = PS[ s1 + ( j + 1 ) ] * Bv[ rb2 + ( ( j + 1 ) * sb2 ) ]; c21 = bz ? v : ( beta * Cv[ pc + rs2 + cs1 ] ) + v;
		v = PS[ s2 + ( j + 2 ) ] * Bv[ rb2 + ( ( j + 2 ) * sb2 ) ]; c22 = bz ? v : ( beta * Cv[ pc + rs2 + cs2 ] ) + v;
		v = PS[ s3 + ( j + 3 ) ] * Bv[ rb2 + ( ( j + 3 ) * sb2 ) ]; c23 = bz ? v : ( beta * Cv[ pc + rs2 + cs3 ] ) + v;
		v = PS[ s0 + ( j + 0 ) ] * Bv[ rb3 + ( ( j + 0 ) * sb2 ) ]; c30 = bz ? v : ( beta * Cv[ pc + rs3 + cs0 ] ) + v;
		v = PS[ s1 + ( j + 1 ) ] * Bv[ rb3 + ( ( j + 1 ) * sb2 ) ]; c31 = bz ? v : ( beta * Cv[ pc + rs3 + cs1 ] ) + v;
		v = PS[ s2 + ( j + 2 ) ] * Bv[ rb3 + ( ( j + 2 ) * sb2 ) ]; c32 = bz ? v : ( beta * Cv[ pc + rs3 + cs2 ] ) + v;
		v = PS[ s3 + ( j + 3 ) ] * Bv[ rb3 + ( ( j + 3 ) * sb2 ) ]; c33 = bz ? v : ( beta * Cv[ pc + rs3 + cs3 ] ) + v;
		for ( l = 0; l < j; l++ ) {
			b0 = Bv[ rb0 + ( l * sb2 ) ];
			b1 = Bv[ rb1 + ( l * sb2 ) ];
			b2 = Bv[ rb2 + ( l * sb2 ) ];
			b3 = Bv[ rb3 + ( l * sb2 ) ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += a0 * b0;
			c01 += a1 * b0;
			c02 += a2 * b0;
			c03 += a3 * b0;
			c10 += a0 * b1;
			c11 += a1 * b1;
			c12 += a2 * b1;
			c13 += a3 * b1;
			c20 += a0 * b2;
			c21 += a1 * b2;
			c22 += a2 * b2;
			c23 += a3 * b2;
			c30 += a0 * b3;
			c31 += a1 * b3;
			c32 += a2 * b3;
			c33 += a3 * b3;
		}
		c00 += PS[ s0 + ( j + 1 ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ];
		c10 += PS[ s0 + ( j + 1 ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ];
		c20 += PS[ s0 + ( j + 1 ) ] * Bv[ rb2 + ( ( j + 1 ) * sb2 ) ];
		c30 += PS[ s0 + ( j + 1 ) ] * Bv[ rb3 + ( ( j + 1 ) * sb2 ) ];
		c00 += PS[ s0 + ( j + 2 ) ] * Bv[ rb0 + ( ( j + 2 ) * sb2 ) ];
		c10 += PS[ s0 + ( j + 2 ) ] * Bv[ rb1 + ( ( j + 2 ) * sb2 ) ];
		c20 += PS[ s0 + ( j + 2 ) ] * Bv[ rb2 + ( ( j + 2 ) * sb2 ) ];
		c30 += PS[ s0 + ( j + 2 ) ] * Bv[ rb3 + ( ( j + 2 ) * sb2 ) ];
		c00 += PS[ s0 + ( j + 3 ) ] * Bv[ rb0 + ( ( j + 3 ) * sb2 ) ];
		c10 += PS[ s0 + ( j + 3 ) ] * Bv[ rb1 + ( ( j + 3 ) * sb2 ) ];
		c20 += PS[ s0 + ( j + 3 ) ] * Bv[ rb2 + ( ( j + 3 ) * sb2 ) ];
		c30 += PS[ s0 + ( j + 3 ) ] * Bv[ rb3 + ( ( j + 3 ) * sb2 ) ];
		c01 += PS[ s1 + ( j + 0 ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ];
		c11 += PS[ s1 + ( j + 0 ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ];
		c21 += PS[ s1 + ( j + 0 ) ] * Bv[ rb2 + ( ( j + 0 ) * sb2 ) ];
		c31 += PS[ s1 + ( j + 0 ) ] * Bv[ rb3 + ( ( j + 0 ) * sb2 ) ];
		c01 += PS[ s1 + ( j + 2 ) ] * Bv[ rb0 + ( ( j + 2 ) * sb2 ) ];
		c11 += PS[ s1 + ( j + 2 ) ] * Bv[ rb1 + ( ( j + 2 ) * sb2 ) ];
		c21 += PS[ s1 + ( j + 2 ) ] * Bv[ rb2 + ( ( j + 2 ) * sb2 ) ];
		c31 += PS[ s1 + ( j + 2 ) ] * Bv[ rb3 + ( ( j + 2 ) * sb2 ) ];
		c01 += PS[ s1 + ( j + 3 ) ] * Bv[ rb0 + ( ( j + 3 ) * sb2 ) ];
		c11 += PS[ s1 + ( j + 3 ) ] * Bv[ rb1 + ( ( j + 3 ) * sb2 ) ];
		c21 += PS[ s1 + ( j + 3 ) ] * Bv[ rb2 + ( ( j + 3 ) * sb2 ) ];
		c31 += PS[ s1 + ( j + 3 ) ] * Bv[ rb3 + ( ( j + 3 ) * sb2 ) ];
		c02 += PS[ s2 + ( j + 0 ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ];
		c12 += PS[ s2 + ( j + 0 ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ];
		c22 += PS[ s2 + ( j + 0 ) ] * Bv[ rb2 + ( ( j + 0 ) * sb2 ) ];
		c32 += PS[ s2 + ( j + 0 ) ] * Bv[ rb3 + ( ( j + 0 ) * sb2 ) ];
		c02 += PS[ s2 + ( j + 1 ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ];
		c12 += PS[ s2 + ( j + 1 ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ];
		c22 += PS[ s2 + ( j + 1 ) ] * Bv[ rb2 + ( ( j + 1 ) * sb2 ) ];
		c32 += PS[ s2 + ( j + 1 ) ] * Bv[ rb3 + ( ( j + 1 ) * sb2 ) ];
		c02 += PS[ s2 + ( j + 3 ) ] * Bv[ rb0 + ( ( j + 3 ) * sb2 ) ];
		c12 += PS[ s2 + ( j + 3 ) ] * Bv[ rb1 + ( ( j + 3 ) * sb2 ) ];
		c22 += PS[ s2 + ( j + 3 ) ] * Bv[ rb2 + ( ( j + 3 ) * sb2 ) ];
		c32 += PS[ s2 + ( j + 3 ) ] * Bv[ rb3 + ( ( j + 3 ) * sb2 ) ];
		c03 += PS[ s3 + ( j + 0 ) ] * Bv[ rb0 + ( ( j + 0 ) * sb2 ) ];
		c13 += PS[ s3 + ( j + 0 ) ] * Bv[ rb1 + ( ( j + 0 ) * sb2 ) ];
		c23 += PS[ s3 + ( j + 0 ) ] * Bv[ rb2 + ( ( j + 0 ) * sb2 ) ];
		c33 += PS[ s3 + ( j + 0 ) ] * Bv[ rb3 + ( ( j + 0 ) * sb2 ) ];
		c03 += PS[ s3 + ( j + 1 ) ] * Bv[ rb0 + ( ( j + 1 ) * sb2 ) ];
		c13 += PS[ s3 + ( j + 1 ) ] * Bv[ rb1 + ( ( j + 1 ) * sb2 ) ];
		c23 += PS[ s3 + ( j + 1 ) ] * Bv[ rb2 + ( ( j + 1 ) * sb2 ) ];
		c33 += PS[ s3 + ( j + 1 ) ] * Bv[ rb3 + ( ( j + 1 ) * sb2 ) ];
		c03 += PS[ s3 + ( j + 2 ) ] * Bv[ rb0 + ( ( j + 2 ) * sb2 ) ];
		c13 += PS[ s3 + ( j + 2 ) ] * Bv[ rb1 + ( ( j + 2 ) * sb2 ) ];
		c23 += PS[ s3 + ( j + 2 ) ] * Bv[ rb2 + ( ( j + 2 ) * sb2 ) ];
		c33 += PS[ s3 + ( j + 2 ) ] * Bv[ rb3 + ( ( j + 2 ) * sb2 ) ];
		for ( l = j + 4; l < N; l++ ) {
			b0 = Bv[ rb0 + ( l * sb2 ) ];
			b1 = Bv[ rb1 + ( l * sb2 ) ];
			b2 = Bv[ rb2 + ( l * sb2 ) ];
			b3 = Bv[ rb3 + ( l * sb2 ) ];
			a0 = PS[ s0 + l ];
			a1 = PS[ s1 + l ];
			a2 = PS[ s2 + l ];
			a3 = PS[ s3 + l ];
			c00 += a0 * b0;
			c01 += a1 * b0;
			c02 += a2 * b0;
			c03 += a3 * b0;
			c10 += a0 * b1;
			c11 += a1 * b1;
			c12 += a2 * b1;
			c13 += a3 * b1;
			c20 += a0 * b2;
			c21 += a1 * b2;
			c22 += a2 * b2;
			c23 += a3 * b2;
			c30 += a0 * b3;
			c31 += a1 * b3;
			c32 += a2 * b3;
			c33 += a3 * b3;
		}
		Cv[ pc + rs0 + cs0 ] = c00;
		Cv[ pc + rs0 + cs1 ] = c01;
		Cv[ pc + rs0 + cs2 ] = c02;
		Cv[ pc + rs0 + cs3 ] = c03;
		Cv[ pc + rs1 + cs0 ] = c10;
		Cv[ pc + rs1 + cs1 ] = c11;
		Cv[ pc + rs1 + cs2 ] = c12;
		Cv[ pc + rs1 + cs3 ] = c13;
		Cv[ pc + rs2 + cs0 ] = c20;
		Cv[ pc + rs2 + cs1 ] = c21;
		Cv[ pc + rs2 + cs2 ] = c22;
		Cv[ pc + rs2 + cs3 ] = c23;
		Cv[ pc + rs3 + cs0 ] = c30;
		Cv[ pc + rs3 + cs1 ] = c31;
		Cv[ pc + rs3 + cs2 ] = c32;
		Cv[ pc + rs3 + cs3 ] = c33;
	}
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
			( upper ? leftUpperTiles : leftLowerTiles )( PS, M, B, sb1, sb2, ob, PX, M, alpha, beta, C, sc1, sc2, oc, i, jc, nb );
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
		rightTiles( PS, N, B, sb1, sb2, ob, N, alpha, beta, C, sc1, sc2, oc, j, mb );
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
