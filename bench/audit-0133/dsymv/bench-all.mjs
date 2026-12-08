// Interleaved process runs: node bench-all.mjs [rounds] ; prints a table of medians and ratios.
import { execFileSync } from 'node:child_process';
const rounds = Number( process.argv[ 2 ] || 5 );
const dir = import.meta.dirname;
const sizes = ( process.env.SIZES || '8,64,512,2048' ).split( ',' ).map( Number );
const configs = JSON.parse( process.env.CONFIGS || '[["no-transpose","col"],["no-transpose","row"],["transpose","col"],["transpose","row"]]' );
const variants = ( process.env.VARIANTS || 'ref,current,proto' ).split( ',' );
const med = ( a ) => { const s = a.slice().sort( ( x, y ) => x - y ); return s[ s.length >> 1 ]; };
console.log( 'op/layout'.padEnd( 20 ) + 'n'.padStart( 6 ) + variants.map( ( v ) => v.padStart( 11 ) ).join( '' ) + '  proto/cur  cur/ref' );
for ( const [ op, lay ] of configs ) for ( const n of sizes ) {
	const res = Object.fromEntries( variants.map( ( v ) => [ v, [] ] ) );
	for ( let r = 0; r < rounds; r++ ) for ( const v of variants ) res[ v ].push( Number( execFileSync( 'node', [ dir + '/bench.mjs', v, String( n ), op, lay ], { env: process.env } ).toString() ) );
	const m = Object.fromEntries( variants.map( ( v ) => [ v, med( res[ v ] ) ] ) );
	console.log( ( op + '/' + lay ).padEnd( 20 ) + String( n ).padStart( 6 ) + variants.map( ( v ) => m[ v ].toPrecision( 4 ).padStart( 11 ) ).join( '' ) + ( m.proto / m.current ).toFixed( 3 ).padStart( 11 ) + ( m.current / m.ref ).toFixed( 3 ).padStart( 9 ) );
}
