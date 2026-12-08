// Shared harness for the gemv/symv/hemv audit (ticket 0133). Scratch only.
import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

export const REPO = fileURLToPath( new URL( '../../..', import.meta.url ) ).replace( /\/$/, '' );
const require = createRequire( REPO + '/package.json' );
export const Complex128 = require( '@stdlib/complex/float64/ctor' );
export const Complex128Array = require( '@stdlib/array/complex128' );

// Seeded RNG (mulberry32)
export function rng( seed ) {
	let a = seed >>> 0;
	return function () {
		a = ( a + 0x6D2B79F5 ) >>> 0;
		let t = a;
		t = Math.imul( t ^ ( t >>> 15 ), t | 1 );
		t ^= t + Math.imul( t ^ ( t >>> 7 ), t | 61 );
		return ( ( t ^ ( t >>> 14 ) ) >>> 0 ) / 4294967296;
	};
}

// Mixed magnitudes, exact zeros, near-cancelling values: rounding order matters.
export function mkval( r ) {
	const u = r();
	if ( u < 0.05 ) return 0.0;
	if ( u < 0.15 ) return ( r() < 0.5 ? -1 : 1 ) * ( 1 + ( 2 ** -30 ) * Math.floor( r() * 8 ) ); // cancellation
	const e = Math.floor( r() * 25 ) - 12;
	return ( ( 2 * r() ) - 1 ) * ( 2 ** e );
}

export const RSCALARS = [ 0.0, 1.0, -1.0, 0.5 ];
export const ZSCALARS = [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0, 1 ] ];

export class Writer {
	constructor() { this.parts = []; }
	i32( arr ) { this.parts.push( Buffer.from( new Int32Array( arr ).buffer ) ); }
	f64( arr ) { this.parts.push( Buffer.from( new Float64Array( arr ).buffer ) ); }
	save( f ) { fs.writeFileSync( f, Buffer.concat( this.parts ) ); }
}

export function vlen( n, inc ) { return Math.max( 1, 1 + ( ( n - 1 ) * Math.abs( inc ) ) ); }

export function buildFortran( dir, driver, kernel, extra = [] ) {
	const src = REPO + '/data/lapack-3.12.1/BLAS/SRC/';
	const arch = process.arch === 'arm64' ? [ '-march=armv8-a' ] : [];
	execFileSync( 'gfortran', [ '-O2', '-ffp-contract=off', ...arch, '-o', dir + '/drv', dir + '/' + driver, src + kernel + '.f', src + 'lsame.f', src + 'xerbla.f', ...extra ], { stdio: 'inherit' } );
}

export function runFortran( dir, inFile, outFile ) {
	execFileSync( dir + '/drv', [ inFile, outFile ], { stdio: 'inherit' } );
	const b = fs.readFileSync( outFile );
	return new Float64Array( b.buffer, b.byteOffset, b.length / 8 );
}

// Layouts for an M-by-N logical matrix (complex: cplx=2). Returns { buf(Float64), s1, s2, off } in element units.
export function layouts( M, N ) {
	const L = [];
	L.push( { tag: 'col', s1: 1, s2: M + 1 } );
	L.push( { tag: 'row', s1: N + 2, s2: 1 } );
	L.push( { tag: 'gen', s1: 2, s2: ( 2 * M ) + 3 } );
	L.push( { tag: 'negcol', s1: -1, s2: -( M + 2 ) } );
	L.push( { tag: 'negrow', s1: N + 1, s2: -1 } );
	return L;
}

export function placeMatrix( get, M, N, lay, cplx ) {
	const { s1, s2 } = lay;
	const off = 1 + ( s1 < 0 ? -s1 * Math.max( M - 1, 0 ) : 0 ) + ( s2 < 0 ? -s2 * Math.max( N - 1, 0 ) : 0 );
	const size = off + ( Math.abs( s1 ) * Math.max( M, 1 ) ) + ( Math.abs( s2 ) * Math.max( N, 1 ) ) + 2;
	const buf = new Float64Array( size * cplx ).fill( NaN );
	for ( let j = 0; j < N; j++ ) {
		for ( let i = 0; i < M; i++ ) {
			const k = ( off + ( i * s1 ) + ( j * s2 ) ) * cplx;
			const v = get( i, j );
			if ( cplx === 1 ) buf[ k ] = v; else { buf[ k ] = v[ 0 ]; buf[ k + 1 ] = v[ 1 ]; }
		}
	}
	return { buf, s1, s2, off };
}

// Vector in Fortran memory layout -> JS buffer with one leading NaN slot.
export function placeVec( fbuf, n, inc, cplx ) {
	const buf = new Float64Array( fbuf.length + cplx ).fill( NaN );
	buf.set( fbuf, cplx );
	const off = 1 + ( inc < 0 ? ( n - 1 ) * -inc : 0 );
	return { buf, off: n > 0 ? off : 1 };
}

export function bitsEqual( a, b ) {
	if ( a.length !== b.length ) return false;
	const ua = new BigUint64Array( a.buffer, a.byteOffset, a.length );
	const ub = new BigUint64Array( b.buffer, b.byteOffset, b.length );
	for ( let i = 0; i < ua.length; i++ ) if ( ua[ i ] !== ub[ i ] ) return false;
	return true;
}

export function median( a ) { const s = a.slice().sort( ( x, y ) => x - y ); return s[ s.length >> 1 ]; }
