// node mins.mjs n combo alpha layout reps v1 v2 ...  (interleaved; min and median per variant)
import { execFileSync } from 'node:child_process';
const [ n, c, a, l, r, ...vs ] = process.argv.slice( 2 );
const S = '/private/tmp/claude-501/s/791664313767/scratchpad/dtrmm';
const res = {}; vs.forEach( ( v ) => { res[ v ] = []; } );
for ( let i = 0; i < Number( r ); i++ ) for ( const v of vs ) res[ v ].push( Number( execFileSync( 'node', [ S + '/bench.mjs', S + '/' + v + '.js', n, c, a, l ] ).toString() ) );
const base = Math.min( ...res[ vs[ 0 ] ] );
console.log( `n=${n} ${c} a=${a} ${l}: ` + vs.map( ( v ) => { const s = res[ v ].slice().sort( ( x, y ) => x - y ); return `${v} min=${s[ 0 ]} (${( s[ 0 ] / base ).toFixed( 3 )})`; } ).join( '  ' ) );
