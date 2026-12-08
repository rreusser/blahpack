// Bit-identity check: gfortran DNRM2/DZNRM2 (3.12.1, -O2 -ffp-contract=off) vs JS variants.
// usage: node check.mjs dnrm2|dznrm2
import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
const K = process.argv[ 2 ] || 'dnrm2';
const CPLX = K === 'dznrm2';
const S = '../../../bench/audit-0133';
const DIR = path.join( S, K );
const REPO = '../../..';
const variants = {
	v0: ( await import( `${REPO}/bench/${K}-opt/variants/v0-reference.js` ) ).default,
	current: ( await import( `${REPO}/lib/blas/${K}/lib/base.js` ) ).default,
	proto: ( await import( `${DIR}/proto.js` ) ).default
};
for ( const p of [ 'proto1', 'proto2' ] ) if ( fs.existsSync( `${DIR}/${p}.js` ) ) variants[ p ] = ( await import( `${DIR}/${p}.js` ) ).default;
let Complex128Array;
if ( CPLX ) Complex128Array = ( await import( `${REPO}/node_modules/@stdlib/array/complex128/lib/index.js` ) ).default;

let seed = 12345;
function rnd() { seed = ( seed * 16807 ) % 2147483647; return seed / 2147483647; }
const TSML = 2 ** -511, TBIG = 2 ** 486;
const gens = {
	uniform: () => 2 * rnd() - 1,
	mixed: () => ( rnd() < 0.5 ? -1 : 1 ) * 10 ** ( 40 * rnd() - 20 ),
	wide: () => ( rnd() < 0.5 ? -1 : 1 ) * 10 ** ( 600 * rnd() - 300 ),
	zeros: () => ( rnd() < 0.4 ? ( rnd() < 0.5 ? 0 : -0 ) : 2 * rnd() - 1 ),
	tiny: () => ( 2 * rnd() - 1 ) * 1e-160,
	big: () => ( 2 * rnd() - 1 ) * 1e150,
	smallmix: () => ( rnd() < 0.2 ? ( 2 * rnd() - 1 ) * 1e-158 : 2 * rnd() - 1 ),
	bigmix: () => ( rnd() < 0.1 ? ( 2 * rnd() - 1 ) * 1e148 : 2 * rnd() - 1 ),
	edge: () => [ TSML, TSML * ( 1 - 2 ** -53 ), TBIG, TBIG * ( 1 + 2 ** -52 ), 0, 1, 2 ** -537.5, 2 ** -538, 1e-200 ][ Math.floor( rnd() * 9 ) ] * ( rnd() < 0.5 ? -1 : 1 ),
	nearthr: () => ( rnd() < 0.5 ? TSML : TBIG ) * ( 1 + ( rnd() - 0.5 ) * 1e-15 ),
	special: () => ( rnd() < 0.1 ? [ NaN, Infinity, -Infinity ][ Math.floor( rnd() * 3 ) ] : 2 * rnd() - 1 ),
	smallmed: () => ( 2 * rnd() - 1 ) * ( rnd() < 0.5 ? 1e-155 : 3e-154 ),
	tinyall: () => ( 2 * rnd() - 1 ) * 1e-310
};
const sizes = [];
for ( let n = 0; n <= 33; n++ ) sizes.push( n );
sizes.push( 64, 129, 1000 );
const strides = [ 1, 2, -1, 3, -2 ];
const cases = [];
for ( const g of Object.keys( gens ) ) for ( const n of sizes ) for ( const s of strides ) {
	const len = n > 0 ? 1 + ( n - 1 ) * Math.abs( s ) : 0;
	const d = new Float64Array( ( CPLX ? 2 : 1 ) * len );
	for ( let i = 0; i < d.length; i++ ) d[ i ] = gens[ g ]();
	cases.push( { g, n, s, len, d } );
}
// write input
const parts = [];
const hdr = new Int32Array( [ cases.length ] );
parts.push( Buffer.from( hdr.buffer ) );
for ( const c of cases ) {
	parts.push( Buffer.from( new Int32Array( [ c.n, c.s, c.len ] ).buffer ) );
	parts.push( Buffer.from( c.d.buffer ) );
}
fs.writeFileSync( `${DIR}/in.bin`, Buffer.concat( parts ) );
execFileSync( `${DIR}/fnrm2`, { cwd: DIR } );
const out = new Float64Array( fs.readFileSync( `${DIR}/out.bin` ).buffer.slice( 0 ) );
const same = ( a, b ) => Object.is( a, b ) || ( a !== a && b !== b );
const finiteGens = new Set( Object.keys( gens ).filter( ( g ) => g !== 'special' ) );
const res = {};
for ( const v of Object.keys( variants ) ) res[ v ] = { total: 0, mism: 0, byGen: {}, ex: [] };
cases.forEach( ( c, k ) => {
	const off = c.s < 0 ? ( c.n - 1 ) * -c.s : 0;
	const xin = CPLX ? new Complex128Array( c.d.buffer ) : c.d;
	for ( const v of Object.keys( variants ) ) {
		const r = variants[ v ]( c.n, xin, c.s, c.n > 0 ? off : 0 );
		res[ v ].total++;
		if ( !same( r, out[ k ] ) ) {
			res[ v ].mism++;
			res[ v ].byGen[ c.g ] = ( res[ v ].byGen[ c.g ] || 0 ) + 1;
			if ( res[ v ].ex.length < 3 ) res[ v ].ex.push( `${c.g} n=${c.n} s=${c.s}: js ${r} f ${out[ k ]}` );
		}
	}
} );
for ( const v of Object.keys( res ) ) console.log( v, `${res[ v ].mism}/${res[ v ].total} mismatches`, JSON.stringify( res[ v ].byGen ), res[ v ].ex.join( ' | ' ) );
