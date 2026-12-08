// Interleaved process runs: node bench-all.mjs [rounds]; medians (µs/call) and new/old.
import { execFileSync } from 'node:child_process';
const rounds = Number( process.argv[ 2 ] || 5 );
const dir = import.meta.dirname;
const sizes = ( process.env.SIZES || '8,64,512,2048' ).split( ',' ).map( Number );
const configs = JSON.parse( process.env.CONFIGS || '[["upper","col"],["upper","row"],["lower","col"],["lower","row"]]' );
const variants = ( process.env.VARIANTS || 'old,new' ).split( ',' );
const med = ( a ) => { const s = a.slice().sort( ( x, y ) => x - y ); return s[ s.length >> 1 ]; };
console.log( 'uplo/layout'.padEnd( 14 ) + 'n'.padStart( 6 ) + variants.map( ( v ) => v.padStart( 11 ) ).join( '' ) + variants.slice( 1 ).map( ( v ) => ( v + '/old' ).padStart( 12 ) ).join( '' ) );
for ( const [ op, lay ] of configs ) for ( const n of sizes ) {
	const res = Object.fromEntries( variants.map( ( v ) => [ v, [] ] ) );
	for ( let r = 0; r < rounds; r++ ) for ( const v of variants ) res[ v ].push( Number( execFileSync( 'node', [ dir + '/bench.mjs', v, String( n ), op, lay ] ).toString() ) );
	const m = Object.fromEntries( variants.map( ( v ) => [ v, med( res[ v ] ) ] ) );
	console.log( ( op + '/' + lay ).padEnd( 14 ) + String( n ).padStart( 6 ) + variants.map( ( v ) => m[ v ].toPrecision( 4 ).padStart( 11 ) ).join( '' ) + variants.slice( 1 ).map( ( v ) => ( m[ v ] / m[ variants[ 0 ] ] ).toFixed( 3 ).padStart( 12 ) ).join( '' ) );
}
