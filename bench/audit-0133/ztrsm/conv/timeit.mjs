// node timeit.mjs "ns" "combos" reps variantPath...
import { execFileSync } from 'node:child_process';
import path from 'node:path';
const [ ns, cs, reps, ...vs ] = process.argv.slice( 2 );
const cwd = path.dirname( new URL( import.meta.url ).pathname );
for ( const n of ns.split( ' ' ) ) for ( const c of cs.split( ' ' ) ) {
	const acc = vs.map( () => [] );
	for ( let r = 0; r < +reps; r++ ) vs.forEach( ( v, i ) => {
		acc[ i ].push( +execFileSync( 'node', [ 'bench.mjs', path.resolve( v ), n, c.split( ':' )[ 0 ], '0.7', c.split( ':' )[ 1 ] || 'col' ], { cwd, stdio: [ 'ignore', 'pipe', 'inherit' ] } ).toString() );
	} );
	const med = acc.map( ( a ) => a.sort( ( x, y ) => x - y )[ ( a.length - 1 ) >> 1 ] ); const mn = acc.map( ( a ) => a[ 0 ] );
	console.log( `n=${n} ${c} ` + vs.map( ( v, i ) => `${path.basename( v )}=${med[ i ]}` ).join( ' ' ) + ` ratios(med)=${med.map( ( m ) => ( m / med[ 0 ] ).toFixed( 3 ) ).join( "," )} ratios(min)=${mn.map( ( m ) => ( m / mn[ 0 ] ).toFixed( 3 ) ).join( "," )}` );
}
