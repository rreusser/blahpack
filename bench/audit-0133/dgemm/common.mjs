// Shared harness for the level-3 audit (dgemm, zgemm, dsymm, zhemm).
import { fileURLToPath } from 'node:url';
import fs from 'node:fs';
import { execFileSync } from 'node:child_process';
import path from 'node:path';

export const ROOT = fileURLToPath( new URL( '../../..', import.meta.url ) );
export const FFLAGS = [ '-O2', '-ffp-contract=off', '-march=armv8-a', '-cpp', '-ffixed-line-length-none' ];

// Seeded RNG (mulberry32)
export function rng( seed ) {
	let a = seed >>> 0;
	const f = () => {
		a = ( a + 0x6D2B79F5 ) >>> 0;
		let t = a;
		t = Math.imul( t ^ ( t >>> 15 ), t | 1 );
		t ^= t + Math.imul( t ^ ( t >>> 7 ), t | 61 );
		return ( ( t ^ ( t >>> 14 ) ) >>> 0 ) / 4294967296;
	};
	f.int = ( lo, hi ) => lo + Math.floor( f() * ( hi - lo + 1 ) ); // inclusive
	f.pick = ( arr ) => arr[ Math.floor( f() * arr.length ) ];
	return f;
}

// Values that make rounding order matter: mixed magnitudes, cancellation,
// exact small integers, signed zeros.
const NONFINITE = !!process.env.NONFINITE;
export function val( r ) {
	if ( NONFINITE && r() < 0.01 ) return r.pick( [ Infinity, -Infinity, NaN ] );
	const u = r();
	if ( u < 0.45 ) return ( 2 * r() ) - 1;
	if ( u < 0.80 ) return ( ( 2 * r() ) - 1 ) * Math.pow( 2, r.int( -30, 30 ) );
	if ( u < 0.90 ) return r.int( -8, 8 ) + ( r() < 0.5 ? 1e-16 * r.int( -4, 4 ) : 0 );
	if ( u < 0.95 ) return 0.0;
	return -0.0;
}

export class Writer {
	constructor() { this.chunks = []; }
	i32( ...xs ) { const b = Buffer.alloc( 4 * xs.length ); xs.forEach( ( x, k ) => b.writeInt32LE( x, 4 * k ) ); this.chunks.push( b ); }
	f64arr( a ) { const f = Float64Array.from( a ); this.chunks.push( Buffer.from( f.buffer ) ); }
	f64( ...xs ) { this.f64arr( xs ); }
	save( file ) { fs.writeFileSync( file, Buffer.concat( this.chunks ) ); }
}

export function readF64( file ) {
	const b = fs.readFileSync( file );
	return new Float64Array( b.buffer, b.byteOffset, b.length / 8 );
}

export function buildFortran( dir, driver, routines ) {
	const exe = path.join( dir, 'drv' );
	const srcs = [ path.join( dir, driver ), ...routines.map( ( r ) => path.join( ROOT, 'data/lapack-3.12.1/BLAS/SRC', r + '.f' ) ) ];
	execFileSync( 'gfortran', [ ...FFLAGS, '-J', dir, '-o', exe, ...srcs ], { stdio: 'inherit' } );
	return exe;
}

export function runFortran( exe, inFile, outFile ) {
	execFileSync( exe, [ inFile, outFile ], { stdio: 'inherit' } );
	return readF64( outFile );
}

// Storage layout for a logical rows x cols matrix with `nc` doubles per
// element (1 real, 2 complex). Returns { buf (Float64Array, NaN-poisoned),
// s1, s2, off } with strides/offsets in ELEMENTS.
export const LAYOUTS = [ 'col', 'row', 'negcol', 'negrow', 'gen' ];
export function makeStorage( rows, cols, layout, nc, get, pad, fill ) {
	const R = Math.max( rows, 1 );
	const Cc = Math.max( cols, 1 );
	let s1, s2, off, total;
	pad = pad || 0;
	switch ( layout ) {
	case 'col': s1 = 1; s2 = R + pad; off = 0; total = s2 * Cc; break;
	case 'row': s1 = Cc + pad; s2 = 1; off = 0; total = s1 * R; break;
	case 'negcol': s1 = -1; s2 = -( R + pad ); off = ( R - 1 ) + ( ( Cc - 1 ) * ( R + pad ) ) + 2; total = off + 3; break;
	case 'negrow': s1 = Cc + pad; s2 = -1; off = Cc - 1 + 1; total = off + ( ( R - 1 ) * ( Cc + pad ) ) + 2; break;
	case 'gen': s1 = 2; s2 = ( 2 * R ) + 3; off = 5; total = off + ( 2 * ( R - 1 ) ) + ( s2 * ( Cc - 1 ) ) + 4; break;
	default: throw new Error( layout );
	}
	const buf = new Float64Array( total * nc ).fill( fill === undefined ? NaN : fill );
	for ( let j = 0; j < cols; j++ ) {
		for ( let i = 0; i < rows; i++ ) {
			const p = ( off + ( i * s1 ) + ( j * s2 ) ) * nc;
			const v = get( i, j );
			if ( nc === 1 ) buf[ p ] = v;
			else { buf[ p ] = v[ 0 ]; buf[ p + 1 ] = v[ 1 ]; }
		}
	}
	return { buf, s1, s2, off, rows, cols, nc };
}

// Read element (i,j) of a storage as doubles
export function at( st, i, j, k ) {
	return st.buf[ ( ( st.off + ( i * st.s1 ) + ( j * st.s2 ) ) * st.nc ) + ( k || 0 ) ];
}

// Indices of storage slots that belong to the logical matrix
export function usedSet( st ) {
	const s = new Set();
	for ( let j = 0; j < st.cols; j++ ) for ( let i = 0; i < st.rows; i++ ) for ( let k = 0; k < st.nc; k++ ) s.add( ( ( st.off + ( i * st.s1 ) + ( j * st.s2 ) ) * st.nc ) + k );
	return s;
}

const F = new Float64Array( 1 );
const U = new BigUint64Array( F.buffer );
export function bits( x ) { F[ 0 ] = x; return U[ 0 ]; }
export function hex( x ) { return bits( x ).toString( 16 ).padStart( 16, '0' ); }
export function same( x, y ) { return bits( x ) === bits( y ) || ( x !== x && y !== y ); }

// Value-identical (tier 2): equal bits, or both zero, or both NaN, or one NaN and the other Inf.
export function valueSame( x, y ) {
	if ( same( x, y ) ) return true;
	if ( x === 0 && y === 0 ) return true;
	if ( ( x !== x && !isFinite( y ) ) || ( y !== y && !isFinite( x ) ) ) return true;
	return false;
}
