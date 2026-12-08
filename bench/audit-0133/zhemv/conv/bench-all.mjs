// Interleaved process runs, old base.js against the converted one: node bench-all.mjs [rounds]
import { execFileSync } from 'node:child_process';
const rounds = Number( process.argv[ 2 ] || 7 );
const dir = import.meta.dirname;
const sizes = ( process.env.SIZES || '8,64,512,2048' ).split( ',' ).map( Number );
const configs = [ [ 'upper', 'col' ], [ 'upper', 'row' ], [ 'lower', 'col' ], [ 'lower', 'row' ] ];
const med = ( a ) => { const s = a.slice().sort( ( x, y ) => x - y ); return s[ s.length >> 1 ]; };
console.log( 'uplo/layout'.padEnd( 14 ) + 'n'.padStart( 6 ) + 'old'.padStart( 11 ) + 'new'.padStart( 11 ) + '  new/old' );
for ( const [ op, lay ] of configs ) for ( const n of sizes ) {
	const res = { old: [], current: [] };
	for ( let r = 0; r < rounds; r++ ) for ( const v of [ 'old', 'current' ] ) res[ v ].push( Number( execFileSync( 'node', [ dir + '/bench.mjs', v, String( n ), op, lay ] ).toString() ) );
	const o = med( res.old ); const c = med( res.current );
	console.log( ( op + '/' + lay ).padEnd( 14 ) + String( n ).padStart( 6 ) + o.toPrecision( 4 ).padStart( 11 ) + c.toPrecision( 4 ).padStart( 11 ) + ( c / o ).toFixed( 3 ).padStart( 9 ) );
}
