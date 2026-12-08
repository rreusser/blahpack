// Bit-identity check: gfortran DTRMV/DTRSV (3.12.1, -O2 -ffp-contract=off) vs JS variants.
// usage: node check.mjs dtrmv|dtrsv
import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
const K = process.argv[ 2 ] || 'dtrmv';
const S = '../../../bench/audit-0133';
const DIR = `${S}/${K}`;
const REPO = '../../..';
const variants = {
	v0: ( await import( `${REPO}/bench/${K}-opt/variants/v0-reference.js` ) ).default,
	current: ( await import( `${REPO}/lib/blas/${K}/lib/base.js` ) ).default
};
for ( const p of [ 'proto' ] ) if ( fs.existsSync( `${DIR}/${p}.js` ) ) variants[ p ] = ( await import( `${DIR}/${p}.js` ) ).default;
let seed = 4242;
function rnd() { seed = ( seed * 16807 ) % 2147483647; return seed / 2147483647; }
const sgn = () => ( rnd() < 0.5 ? -1 : 1 );
const classes = {
	uniform: { a: () => 2 * rnd() - 1, x: () => 2 * rnd() - 1 },
	mixed: { a: () => sgn() * 10 ** ( 8 * rnd() - 4 ), x: () => sgn() * 10 ** ( 8 * rnd() - 4 ) },
	cancel: { a: () => sgn() * ( 1 + rnd() * 1e-3 ), x: () => sgn() * ( rnd() < 0.5 ? 1e8 : 1 ) * ( 1 + rnd() ) },
	zeros: { a: () => 2 * rnd() - 1, x: () => ( rnd() < 0.3 ? 0 : 2 * rnd() - 1 ) }
};
const sizes = [];
for ( let n = 0; n <= 33; n++ ) sizes.push( n );
sizes.push( 64, 129 );
const xstrides = [ 1, 2, -1, -3 ];
const cases = [];
for ( const cl of Object.keys( classes ) ) for ( const n of sizes ) for ( const iu of [ 0, 1 ] ) for ( const it of [ 0, 1 ] ) for ( const id of [ 0, 1 ] ) for ( const sx of xstrides ) {
	// logical A (col-major n x n), poisoned outside the referenced triangle
	const L = new Float64Array( n * n );
	for ( let j = 0; j < n; j++ ) for ( let i = 0; i < n; i++ ) {
		let v;
		if ( ( iu && i > j ) || ( !iu && i < j ) || ( i === j && !id ) ) v = NaN;
		else if ( i === j ) v = K === 'dtrsv' ? sgn() * ( 1 + 2 * rnd() ) : classes[ cl ].a();
		else v = classes[ cl ].a() * ( K === 'dtrsv' ? 0.5 : 1 );
		L[ i + j * n ] = v;
	}
	const len = n > 0 ? 1 + ( n - 1 ) * Math.abs( sx ) : 0;
	const xp = new Float64Array( len ).fill( NaN );
	const off = sx < 0 ? ( n - 1 ) * -sx : 0;
	for ( let k = 0; k < n; k++ ) xp[ off + k * sx ] = classes[ cl ].x();
	cases.push( { cl, n, iu, it, id, sx, L, xp, off } );
}
const parts = [ Buffer.from( new Int32Array( [ cases.length ] ).buffer ) ];
for ( const c of cases ) {
	const lda = Math.max( 1, c.n );
	parts.push( Buffer.from( new Int32Array( [ c.iu, c.it, c.id, c.n, lda, c.sx, c.n * c.n, c.xp.length ] ).buffer ) );
	parts.push( Buffer.from( c.L.buffer ), Buffer.from( c.xp.buffer ) );
}
fs.writeFileSync( `${DIR}/in.bin`, Buffer.concat( parts ) );
execFileSync( `${DIR}/${K === 'dtrmv' ? 'ftrmv' : 'ftrsv'}`, { cwd: DIR } );
const out = new Float64Array( fs.readFileSync( `${DIR}/out.bin` ).buffer.slice( 0 ) );
const same = ( a, b ) => Object.is( a, b ) || ( a !== a && b !== b );
// JS layouts of the same logical matrix: [name, sa1, sa2, offset, size]
function layouts( n ) {
	const P = n + 3;
	return [
		[ 'col', 1, P, 0 ],
		[ 'row', P, 1, 0 ],
		[ 'neg', -1, -P, ( n - 1 ) + ( n - 1 ) * P + 2 ],
		[ 'gen', 2, 2 * P + 1, 5 ]
	];
}
const res = {};
for ( const v of Object.keys( variants ) ) res[ v ] = { total: 0, mism: 0, by: {}, ex: [] };
let pos = 0;
for ( const c of cases ) {
	const exp = out.subarray( pos, pos + c.xp.length ); pos += c.xp.length;
	for ( const [ ln, sa1, sa2, oa ] of layouts( c.n ) ) {
		const size = oa + Math.abs( sa1 ) * ( c.n + 1 ) + Math.abs( sa2 ) * ( c.n + 1 ) + 8;
		const A = new Float64Array( size ).fill( NaN );
		for ( let j = 0; j < c.n; j++ ) for ( let i = 0; i < c.n; i++ ) A[ oa + i * sa1 + j * sa2 ] = c.L[ i + j * c.n ];
		for ( const v of Object.keys( variants ) ) {
			const x = c.xp.slice();
			variants[ v ]( c.iu ? 'upper' : 'lower', c.it ? 'transpose' : 'no-transpose', c.id ? 'non-unit' : 'unit', c.n, A, sa1, sa2, oa, x, c.sx, c.off );
			let bad = 0;
			for ( let k = 0; k < x.length; k++ ) if ( !same( x[ k ], exp[ k ] ) ) bad++;
			res[ v ].total++;
			if ( bad ) {
				res[ v ].mism++;
				const key = `${c.iu ? 'U' : 'L'}${c.it ? 'T' : 'N'}${c.id ? 'N' : 'U'}`;
				res[ v ].by[ key ] = ( res[ v ].by[ key ] || 0 ) + 1;
				if ( res[ v ].ex.length < 3 ) res[ v ].ex.push( `${c.cl} ${key} n=${c.n} ${ln} sx=${c.sx} (${bad} entries)` );
			}
		}
	}
}
for ( const v of Object.keys( res ) ) console.log( v, `${res[ v ].mism}/${res[ v ].total} mismatching cases`, JSON.stringify( res[ v ].by ), res[ v ].ex.join( ' | ' ) );
