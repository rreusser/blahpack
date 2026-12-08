// node cmp.mjs <n> <combo> <col|row> <reps> file...: interleaved processes; min and median per file.
import { execFileSync } from 'node:child_process';
const [ n, combo, lay, reps, ...files ] = process.argv.slice( 2 );
const res = files.map( () => [] );
for ( let r = 0; r < Number( reps ); r++ ) {
	files.forEach( ( f, i ) => {
		res[ i ].push( Number( execFileSync( 'node', [ 'bench.mjs', f, n, combo, lay ], { cwd: import.meta.dirname } ).toString() ) );
	} );
}
const med = ( a ) => a.slice().sort( ( x, y ) => x - y )[ ( a.length - 1 ) >> 1 ];
const base = med( res[ 0 ] );
files.forEach( ( f, i ) => console.log( `${n} ${combo} ${lay} ${f.split( '/' ).slice( -2 ).join( '/' )}: min ${Math.min( ...res[ i ] ).toFixed( 3 )} med ${med( res[ i ] ).toFixed( 3 )} ratio ${( med( res[ i ] ) / base ).toFixed( 3 )}` ) );
