// Shared harness for the trmm/trsm audit (ticket 0133). Scratch only.
import { writeFileSync, readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import Complex128Array from '../../../../../node_modules/@stdlib/array/complex128/lib/index.js';
import Complex128 from '../../../../../node_modules/@stdlib/complex/float64/ctor/lib/index.js';

export { Complex128Array, Complex128 };

export function rng( seed ) {
	let s = seed >>> 0;
	return function next() {
		s = ( s + 0x6D2B79F5 ) >>> 0;
		let t = s;
		t = Math.imul( t ^ ( t >>> 15 ), t | 1 );
		t ^= t + Math.imul( t ^ ( t >>> 7 ), t | 61 );
		return ( ( t ^ ( t >>> 14 ) ) >>> 0 ) / 4294967296;
	};
}

const SIDES = [ 'left', 'right' ];
const UPLOS = [ 'upper', 'lower' ];
const DIAGS = [ 'non-unit', 'unit' ];

export function combos( complex ) {
	const T = complex ? [ 'no-transpose', 'transpose', 'conjugate-transpose' ] : [ 'no-transpose', 'transpose' ];
	const out = [];
	for ( const side of SIDES ) for ( const uplo of UPLOS ) for ( const transa of T ) for ( const diag of DIAGS ) out.push( { side, uplo, transa, diag } );
	return out;
}

export function sizes() {
	const out = [];
	for ( let s = 0; s <= 33; s++ ) {
		out.push( [ s, s ] );
		out.push( [ s, ( ( s * 7 ) + 5 ) % 34 ] );
	}
	out.push( [ 64, 64 ], [ 64, 129 ], [ 129, 64 ], [ 129, 129 ], [ 1, 129 ], [ 129, 3 ] );
	return out;
}

// Mixed-magnitude value: makes summation order visible.
function mixed( r, lo, hi ) {
	if ( process.env.NONFINITE && r() < 0.02 ) { const u = r(); return ( u < 0.33 ) ? Infinity : ( ( u < 0.66 ) ? -Infinity : NaN ); }
	if ( process.env.TINY && r() < 0.1 ) return ( r() < 0.5 ? -1 : 1 ) * ( 2 ** -1074 ) * Math.floor( 1 + ( r() * 3 ) );
	if ( process.env.ZEROS && r() < 0.15 ) return ( r() < 0.5 ) ? 0.0 : -0.0;
	if ( process.env.ZEROS && r() < 0.15 ) return ( r() < 0.5 ? -1 : 1 ) * Math.floor( 1 + ( r() * 4 ) );
	const e = lo + Math.floor( r() * ( hi - lo + 1 ) );
	return ( r() < 0.5 ? -1 : 1 ) * ( 1 + r() ) * ( 2 ** e );
}

// Logical (col-major, dense) triangular A of order K. kind 'mm' or 'sm'.
// Unstored triangle and (unit) diagonal are NaN-poisoned.
export function genA( r, K, uplo, diag, kind, complex ) {
	const w = complex ? 2 : 1;
	const A = new Float64Array( K * K * w ).fill( NaN );
	for ( let j = 0; j < K; j++ ) {
		for ( let i = 0; i < K; i++ ) {
			const stored = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
			if ( !stored ) continue;
			if ( i === j && diag === 'unit' ) continue;
			for ( let c = 0; c < w; c++ ) {
				let v;
				if ( kind === 'mm' ) {
					v = mixed( r, -12, 12 );
				} else if ( i === j ) {
					v = ( c === 0 ) ? ( r() < 0.5 ? -1 : 1 ) * ( 1 + r() ) : ( r() - 0.5 );
				} else {
					v = mixed( r, -10, 0 ) / Math.max( K, 1 );
				}
				A[ ( ( i + ( j * K ) ) * w ) + c ] = v;
			}
		}
	}
	return A;
}

export function genB( r, M, N, complex ) {
	const w = complex ? 2 : 1;
	const B = new Float64Array( M * N * w );
	for ( let i = 0; i < B.length; i++ ) B[ i ] = mixed( r, -20, 20 );
	return B;
}

export function alphas( complex ) {
	if ( !complex ) return [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0.7364589123091, 0 ] ];
	return [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0.7364589123091, -1.3192385127 ], [ 0, 1 ] ];
}

// Layouts: returns { s1, s2, off, len } for a rows x cols matrix.
export const LAYOUTS = [ 'col', 'colpad', 'row', 'neg', 'strided' ];
export function layout( name, rows, cols, r ) {
	let s1;
	let s2;
	let off = 0;
	const R = Math.max( rows, 1 );
	const C = Math.max( cols, 1 );
	switch ( name ) {
	case 'col': s1 = 1; s2 = R; break;
	case 'colpad': s1 = 1; s2 = R + 3; off = 2; break;
	case 'row': s1 = C + 1; s2 = 1; off = 1; break;
	case 'neg': s1 = -1; s2 = -( R + 1 ); off = ( ( R - 1 ) * 1 ) + ( ( C - 1 ) * ( R + 1 ) ) + 3; break;
	case 'strided': s1 = 2 * C + 1; s2 = -2; off = 2 * ( C - 1 ) + 1; break;
	default: throw new Error( name );
	}
	let mx = off;
	for ( const i of [ 0, rows - 1 ] ) for ( const j of [ 0, cols - 1 ] ) mx = Math.max( mx, off + ( i * s1 ) + ( j * s2 ) );
	return { s1, s2, off, len: mx + 4 };
}

// Place logical col-major X (rows x cols, w doubles per elem) into storage.
export function place( X, rows, cols, L, w, fill ) {
	const S = new Float64Array( L.len * w ).fill( fill );
	for ( let j = 0; j < cols; j++ ) for ( let i = 0; i < rows; i++ ) for ( let c = 0; c < w; c++ ) S[ ( ( L.off + ( i * L.s1 ) + ( j * L.s2 ) ) * w ) + c ] = X[ ( ( i + ( j * rows ) ) * w ) + c ];
	return S;
}

export function bitsEqual( a, b ) {
	if ( a.length !== b.length ) return false;
	const x = new BigUint64Array( a.buffer, a.byteOffset, a.length );
	const y = new BigUint64Array( b.buffer, b.byteOffset, b.length );
	for ( let i = 0; i < x.length; i++ ) if ( x[ i ] !== y[ i ] ) return false;
	return true;
}

export function countDiff( a, b ) {
	const x = new BigUint64Array( a.buffer, a.byteOffset, a.length );
	const y = new BigUint64Array( b.buffer, b.byteOffset, b.length );
	let n = 0;
	for ( let i = 0; i < x.length; i++ ) if ( x[ i ] !== y[ i ] ) n++;
	return n;
}

// Run the gfortran driver on col-major cases {c, M, N, alpha, A (K*K*w), B (M*N*w)}.
// LDA = K, LDB = M (min 1). Returns array of Float64Array B results.
export function runFortran( exe, cases, complex, tmp ) {
	const w = complex ? 2 : 1;
	const parts = [];
	const code = { left: 0, right: 1, upper: 0, lower: 1, 'no-transpose': 0, 'transpose': 1, 'conjugate-transpose': 2, 'non-unit': 0, 'unit': 1 };
	for ( const k of cases ) {
		const K = k.c.side === 'left' ? k.M : k.N;
		const lda = Math.max( K, 1 );
		const ldb = Math.max( k.M, 1 );
		const h = new Int32Array( [ code[ k.c.side ], code[ k.c.uplo ], code[ k.c.transa ], code[ k.c.diag ], k.M, k.N, lda, ldb ] );
		parts.push( Buffer.from( h.buffer ) );
		parts.push( Buffer.from( new Float64Array( complex ? k.alpha : [ k.alpha[ 0 ] ] ).buffer ) );
		parts.push( Buffer.from( k.A.buffer, 0, K * K * w * 8 ) );
		parts.push( k.M === 0 ? Buffer.alloc( k.N * w * 8 ) : Buffer.from( k.B.buffer, 0, k.M * k.N * w * 8 ) );
	}
	parts.push( Buffer.from( new Int32Array( [ -1, 0, 0, 0, 0, 0, 0, 0 ] ).buffer ) );
	writeFileSync( tmp + '.in', Buffer.concat( parts ) );
	execFileSync( exe, [ tmp + '.in', tmp + '.out' ] );
	const buf = readFileSync( tmp + '.out' );
	const all = new Float64Array( buf.buffer, buf.byteOffset, buf.length / 8 );
	const out = [];
	let p = 0;
	for ( const k of cases ) {
		const n = k.M * k.N * w;
		out.push( all.slice( p, p + n ) );
		p += Math.max( k.M, 1 ) * k.N * w;
	}
	return out;
}

// Call a JS kernel on logical col-major inputs placed in layouts LA / LB.
// Returns the full B storage after the call (and checks A untouched).
export function callJS( fn, k, LAname, LBname, complex, r ) {
	const w = complex ? 2 : 1;
	const K = k.c.side === 'left' ? k.M : k.N;
	const LA = layout( LAname, K, K, r );
	const LB = layout( LBname, k.M, k.N, r );
	const As = place( k.A, K, K, LA, w, NaN );
	const Bs = place( k.B, k.M, k.N, LB, w, NaN );
	const A0 = As.slice();
	if ( complex ) {
		const Ac = new Complex128Array( As.buffer );
		const Bc = new Complex128Array( Bs.buffer );
		fn( k.c.side, k.c.uplo, k.c.transa, k.c.diag, k.M, k.N, new Complex128( k.alpha[ 0 ], k.alpha[ 1 ] ), Ac, LA.s1, LA.s2, LA.off, Bc, LB.s1, LB.s2, LB.off );
	} else {
		fn( k.c.side, k.c.uplo, k.c.transa, k.c.diag, k.M, k.N, k.alpha[ 0 ], As, LA.s1, LA.s2, LA.off, Bs, LB.s1, LB.s2, LB.off );
	}
	if ( !bitsEqual( A0, As ) ) throw new Error( 'A modified' );
	return { Bs, LB };
}

export function extract( Bs, LB, M, N, w ) {
	const X = new Float64Array( M * N * w );
	for ( let j = 0; j < N; j++ ) for ( let i = 0; i < M; i++ ) for ( let c = 0; c < w; c++ ) X[ ( ( i + ( j * M ) ) * w ) + c ] = Bs[ ( ( LB.off + ( i * LB.s1 ) + ( j * LB.s2 ) ) * w ) + c ];
	return X;
}

export function buildCases( complex, kind, seed ) {
	const r = rng( seed );
	const out = [];
	for ( const c of combos( complex ) ) {
		for ( const alpha of alphas( complex ) ) {
			for ( const [ M, N ] of sizes() ) {
				const K = c.side === 'left' ? M : N;
				out.push( { c, M, N, alpha, A: genA( r, K, c.uplo, c.diag, kind, complex ), B: genB( r, M, N, complex ) } );
			}
		}
	}
	return out;
}
