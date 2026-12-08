// Shared bit-identity harness for dsyrk / dsyr2k / zherk / zher2k (ticket 0133 audit).
// Usage (from a per-kernel check.mjs): run( { kernel, impls, quick } )
import { execFileSync } from 'node:child_process';
import { writeFileSync, readFileSync } from 'node:fs';
import Complex128Array from '../../../../../node_modules/@stdlib/array/complex128/lib/index.js';
import Complex128 from '../../../../../node_modules/@stdlib/complex/float64/ctor/lib/index.js';

const HERE = new URL( '.', import.meta.url ).pathname;
const KID = { dsyrk: 0, dsyr2k: 1, zherk: 2, zher2k: 3 };

let seed = 12345;
function rnd() { seed = ( seed * 16807 ) % 2147483647; return seed / 2147483647; }
function ri( a, b ) { return a + Math.floor( rnd() * ( b - a + 1 ) ); }

function genVal( mode ) {
	switch ( mode ) {
	case 0: return ( 2 * rnd() ) - 1;
	case 1: return ( rnd() - 0.5 ) * ( 2 ** ri( -30, 30 ) );
	case 2: return ( ri( -3, 3 ) / 7 ) + ( ( rnd() < 0.5 ) ? ( rnd() - 0.5 ) * 2 ** -40 : 0 ) || 0.5;
	default: return ( rnd() < 0.15 ) ? 0.0 : ( 2 * rnd() ) - 1;
	}
}
function genArr( n, mode, nf ) {
	const x = new Float64Array( n );
	for ( let i = 0; i < n; i++ ) {
		x[ i ] = genVal( nf ? 3 : mode );
		if ( nf && rnd() < 0.03 ) x[ i ] = [ Infinity, -Infinity, NaN ][ ri( 0, 2 ) ];
	}
	return x;
}

// Layouts: [s1, s2] in element units for an R x Cc matrix.
function layouts( R, Cc ) {
	const r = Math.max( R, 1 ), c = Math.max( Cc, 1 );
	return [
		[ 1, r, 0 ],              // col-major
		[ c, 1, 3 ],              // row-major, offset
		[ 2, ( 2 * r ) + 3, 5 ],  // col-major, non-unit stride, padded ld
		[ -1, -r, 2 ],            // negative strides (col-major reversed)
		[ -( ( 3 * c ) + 1 ), 3, 1 ]  // mixed sign, row-major-ish, non-unit stride
	];
}
// Embed a logical col-major R x Cc matrix (ne doubles per element) into poisoned storage.
function embed( data, R, Cc, ne, lay ) {
	const [ s1, s2, pad ] = lay;
	let min = 0, max = 0;
	for ( const i of [ 0, R - 1 ] ) for ( const j of [ 0, Cc - 1 ] ) {
		const v = ( i * s1 ) + ( j * s2 ); if ( v < min ) min = v; if ( v > max ) max = v;
	}
	const off = pad - min;
	const len = ( R > 0 && Cc > 0 ) ? off + max + 1 + pad : pad + 1;
	const buf = new Float64Array( len * ne ).fill( NaN );
	for ( let j = 0; j < Cc; j++ ) for ( let i = 0; i < R; i++ ) for ( let e = 0; e < ne; e++ ) {
		buf[ ( ( off + ( i * s1 ) + ( j * s2 ) ) * ne ) + e ] = data[ ( ( i + ( j * R ) ) * ne ) + e ];
	}
	return { buf, off, s1, s2 };
}
function extract( emb, R, Cc, ne ) {
	const out = new Float64Array( R * Cc * ne );
	for ( let j = 0; j < Cc; j++ ) for ( let i = 0; i < R; i++ ) for ( let e = 0; e < ne; e++ ) {
		out[ ( ( i + ( j * R ) ) * ne ) + e ] = emb.buf[ ( ( emb.off + ( i * emb.s1 ) + ( j * emb.s2 ) ) * ne ) + e ];
	}
	return out;
}

export function makeCases( kernel, opts = {} ) {
	const cx = kernel[ 0 ] === 'z';
	const two = kernel.endsWith( '2k' );
	const realAB = [ [ 0, 0 ], [ 1, 1 ], [ -1, 0 ], [ 0.5, -1 ], [ 0.7368, 0.5 ], [ 1, 0 ], [ 0, 1 ], [ -1, 1 ], [ 0.5, 0.5 ], [ 0.7368, 0.3141 ], [ 1, -1 ], [ 0, 0.5 ], [ -1, -1 ], [ 0.5, 0 ], [ -0.7368, 1 ], [ 1, 0.5 ], [ 0, -1 ], [ -1, 0.5 ], [ 0.5, 1 ], [ 0.7368, 0 ], [ 1, 0.3141 ], [ 0, 0.3141 ], [ -1, 0.3141 ], [ 0.5, 0.3141 ], [ 0.7368, -1 ] ];
	const calphas = [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0.7368, -0.4321 ], [ 0, 0.625 ] ];
	const cases = [];
	const Ns = process.env.BIGK ? [ 4, 5, 8, 9, 12, 13, 17 ] : opts.Ns || [ ...Array( 34 ).keys(), 64, 129 ];
	let combo = 0;
	for ( const N of Ns ) {
		const Ks = process.env.BIGK ? [ 255, 256, 257, 513, 700 ] : ( N >= 64 ) ? [ 1, 17, 64 ] : ( process.env.NOK0 ? [ 1, 2, 3, 4, 5, 7, 17, 33 ] : [ 0, 1, 2, 3, 4, 5, 7, 17, 33 ] );
		for ( const K of Ks ) for ( let up = 0; up < 2; up++ ) for ( let tr = 0; tr < 2; tr++ ) {
			const nab = ( N <= 9 ) ? 25 : ( N >= 64 ? 3 : 5 );
			for ( let q = 0; q < nab; q++ ) {
				const ab = ( N <= 9 ) ? realAB[ q ] : realAB[ ( combo++ ) % 25 ];
				let alpha = ab[ 0 ];
				if ( cx && two ) {
					const ca = calphas[ ( q + N + K ) % 6 ];
					alpha = ( ab[ 0 ] === 0 ) ? [ 0, 0 ] : ( ca[ 0 ] === 0 && ca[ 1 ] === 0 ? [ ab[ 0 ], 0 ] : ca );
				}
				const mode = ( q + N + K + up ) % 4;
				const nra = tr ? K : N, ka = tr ? N : K;
				const ne = cx ? 2 : 1;
				const NF = !!process.env.NONFINITE;
				const NZ = !!process.env.NEGZC; const A = genArr( nra * ka * ne, NZ ? 3 : mode, NF );
				const B = two ? genArr( nra * ka * ne, NZ ? 3 : ( mode + 1 ) % 4, NF ) : null;
				const C = genArr( N * N * ne, NZ ? 3 : 0 ); if ( NZ ) { for ( let q2 = 0; q2 < C.length; q2++ ) if ( C[ q2 ] === 0 ) C[ q2 ] = -0; }
				cases.push( { up, tr, N, K, alpha, beta: ab[ 1 ], A, B, C, nra, ka, ne, mode } );
			}
		}
	}
	return cases;
}

export function runFortran( kernel, cases ) {
	const kid = KID[ kernel ];
	const parts = [];
	for ( const c of cases ) {
		parts.push( Buffer.from( new Int32Array( [ kid, c.up, c.tr, c.N, c.K ] ).buffer ) );
		const sc = ( kid === 3 ) ? [ c.alpha[ 0 ], c.alpha[ 1 ], c.beta ] : [ c.alpha, c.beta ];
		parts.push( Buffer.from( new Float64Array( sc ).buffer ) );
		parts.push( Buffer.from( c.A.buffer ) );
		if ( c.B ) parts.push( Buffer.from( c.B.buffer ) );
		parts.push( Buffer.from( c.C.buffer ) );
	}
	const fin = HERE + `in.bin`;
	const fout = HERE + `out.bin`;
	writeFileSync( fin, Buffer.concat( parts ) );
	execFileSync( HERE + 'drv', [ fin, fout ] );
	const out = readFileSync( fout );
	const all = new Float64Array( out.buffer, out.byteOffset, out.length / 8 );
	let p = 0;
	for ( const c of cases ) { const n = c.N * c.N * c.ne; c.ref = all.slice( p, p + n ); p += n; }
	if ( p !== all.length ) throw new Error( 'fortran output length mismatch' );
}

function callImpl( kernel, fn, c, layA, layB, layC ) {
	const cx = c.ne === 2;
	const eA = embed( c.A, c.nra, c.ka, c.ne, layA );
	const eB = c.B ? embed( c.B, c.nra, c.ka, c.ne, layB ) : null;
	const eC = embed( c.C, c.N, c.N, c.ne, layC );
	const wrap = ( e ) => ( cx ? new Complex128Array( e.buf.buffer ) : e.buf );
	const uplo = c.up ? 'lower' : 'upper';
	const trans = c.tr ? ( cx ? 'conjugate-transpose' : 'transpose' ) : 'no-transpose';
	const alpha = ( kernel === 'zher2k' ) ? new Complex128( c.alpha[ 0 ], c.alpha[ 1 ] ) : c.alpha;
	if ( eB ) fn( uplo, trans, c.N, c.K, alpha, wrap( eA ), eA.s1, eA.s2, eA.off, wrap( eB ), eB.s1, eB.s2, eB.off, c.beta, wrap( eC ), eC.s1, eC.s2, eC.off );
	else fn( uplo, trans, c.N, c.K, alpha, wrap( eA ), eA.s1, eA.s2, eA.off, c.beta, wrap( eC ), eC.s1, eC.s2, eC.off );
	// A, B must be untouched (including poison)
	return extract( eC, c.N, c.N, c.ne );
}

const u64 = new BigUint64Array( 1 ), f64 = new Float64Array( u64.buffer );
function bits( x ) { f64[ 0 ] = x; return u64[ 0 ]; }

export function compare( kernel, cases, impls, opts = {} ) {
	const res = {};
	for ( const [ name, fn ] of Object.entries( impls ) ) {
		const r = { calls: 0, cases: 0, badCases: 0, badBits: 0, signedZeroOnly: 0, byBranch: {}, first: null };
		for ( let ci = 0; ci < cases.length; ci++ ) {
			const c = cases[ ci ];
			const nl = ( opts.layouts === 1 || c.N >= 64 ) ? 2 : 5;
			let caseBad = false;
			for ( let L = 0; L < nl; L++ ) {
				const la = layouts( c.nra, c.ka ), lc = layouts( c.N, c.N );
				const out = callImpl( kernel, fn, c, la[ L ], la[ ( L + 2 ) % 5 ], lc[ ( L + 1 ) % 5 ] );
				r.calls++;
				let bad = 0, sz = 0;
				for ( let k = 0; k < out.length; k++ ) {
					if ( bits( out[ k ] ) !== bits( c.ref[ k ] ) && !( Number.isNaN( out[ k ] ) && Number.isNaN( c.ref[ k ] ) ) ) {
						if ( ( out[ k ] === 0 ) !== ( c.ref[ k ] === 0 ) ) r.zeroValElems = ( r.zeroValElems || 0 ) + 1;
						if ( out[ k ] === 0 && c.ref[ k ] === 0 ) { sz++; r.zeroSignElems = ( r.zeroSignElems || 0 ) + 1; } else bad++;
					}
				}
				const br = `${c.up ? 'L' : 'U'}${c.tr ? 'T' : 'N'} beta=${c.beta === 0 ? '0' : c.beta === 1 ? '1' : 'x'} alpha=${( Array.isArray( c.alpha ) ? ( c.alpha[ 0 ] === 0 && c.alpha[ 1 ] === 0 ) : c.alpha === 0 ) ? '0' : 'x'}`;
				r.byBranch[ br ] = r.byBranch[ br ] || { calls: 0, bad: 0, sz: 0 };
				r.byBranch[ br ].calls++;
				if ( bad ) { r.byBranch[ br ].bad++; caseBad = true; r.badBits += bad; if ( !r.first ) r.first = { ci, L, N: c.N, K: c.K, up: c.up, tr: c.tr, alpha: c.alpha, beta: c.beta, mode: c.mode, bad }; }
				else if ( sz ) { r.byBranch[ br ].sz++; r.signedZeroOnly++; }
			}
			r.cases++;
			if ( caseBad ) r.badCases++;
		}
		res[ name ] = r;
	}
	return res;
}

export function report( res ) {
	for ( const [ name, r ] of Object.entries( res ) ) {
		console.log( `\n== ${name}: cases ${r.cases}, calls ${r.calls}, cases with value mismatch ${r.badCases}, mismatching doubles ${r.badBits}, calls differing only in signed zeros ${r.signedZeroOnly}, zero-sign element differences (all calls) ${r.zeroSignElems || 0}, zero-vs-nonzero ${r.zeroValElems || 0}` );
		for ( const [ b, v ] of Object.entries( r.byBranch ).sort() ) console.log( `   ${b.padEnd( 22 )} calls ${String( v.calls ).padStart( 6 )}  value-mismatch ${String( v.bad ).padStart( 6 )}  signed-zero-only ${v.sz}` );
		if ( r.first ) console.log( '   first mismatch:', JSON.stringify( r.first ) );
	}
}
