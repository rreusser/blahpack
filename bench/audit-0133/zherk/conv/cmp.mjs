// node cmp.mjs rounds n up tr lay v1 v2 ...  -> median per variant (interleaved processes)
import { execFileSync } from 'node:child_process';
const [ R, n, up, tr, lay, ...vs ] = process.argv.slice( 2 );
const T = {}; for ( const v of vs ) T[ v ] = [];
for ( let r = 0; r < +R; r++ ) for ( const v of vs ) T[ v ].push( +execFileSync( 'node', [ 'bench.mjs', v, n, up, tr, lay ], { cwd: new URL( '.', import.meta.url ).pathname } ).toString() );
const med = ( a ) => a.slice().sort( ( x, y ) => x - y )[ ( a.length - 1 ) >> 1 ];
const base = med( T[ vs[ 0 ] ] );
for ( const v of vs ) console.log( `${n} ${up} ${tr} ${lay} ${v.padEnd( 10 )} ${med( T[ v ] ).toPrecision( 5 )}  x${( med( T[ v ] ) / base ).toFixed( 3 )}` );
