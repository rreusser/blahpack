// usage: node timing.mjs <kernel> <sizes comma> [variants comma] [reps]
// interleaves processes of <kernel>/bench.mjs; prints median-of-reps table and ratios.
import { execFileSync } from 'node:child_process';
const [ K, sz, vs = 'current,proto,ref', reps = '5', ...extra ] = process.argv.slice( 2 );
const S = '../../bench/audit-0133';
const sizes = sz.split( ',' ), variants = vs.split( ',' );
const t = {};
for ( let r = 0; r < +reps; r++ ) for ( const n of sizes ) for ( const v of variants ) {
	const out = execFileSync( 'node', [ `${S}/${K}/bench.mjs`, v, n, ...extra ] ).toString().trim();
	( t[ n + v ] ||= [] ).push( +out );
}
const med = ( a ) => a.slice().sort( ( x, y ) => x - y )[ a.length >> 1 ];
console.log( [ 'n', ...variants.map( ( v ) => v + ' us' ), 'proto/current', 'current/ref' ].join( '\t' ) );
for ( const n of sizes ) {
	const m = Object.fromEntries( variants.map( ( v ) => [ v, med( t[ n + v ] ) ] ) );
	console.log( [ n, ...variants.map( ( v ) => m[ v ].toFixed( 4 ) ), ( m.proto / m.current ).toFixed( 3 ), ( m.current / m.ref ).toFixed( 3 ) ].join( '\t' ) );
}
