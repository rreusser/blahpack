// Counts refOrder fixture runs (case x layout x stride) whose bits differ, per kernel.
import fs from 'node:fs';
const R = new URL( '../../../', import.meta.url );
const kernels = { old: ( await import( new URL( 'bench/audit-0133/dtrsv/old/base.js', R ) ) ).default, new: ( await import( new URL( 'lib/blas/dtrsv/lib/base.js', R ) ) ).default };
const D = new URL( 'lib/blas/dtrsv/test/fixtures/', R );
const hx = ( h ) => new Float64Array( new BigUint64Array( [ BigInt( '0x' + h ) ] ).buffer )[ 0 ];
const bits = ( v ) => new BigUint64Array( new Float64Array( [ v ] ).buffer )[ 0 ];
for ( const [ name, k ] of Object.entries( kernels ) ) {
	let tot = 0, bad = 0; const by = {};
	for ( const f of fs.readdirSync( D ).filter( ( f ) => f.startsWith( 'reforder' ) ) ) {
		const tc = JSON.parse( fs.readFileSync( new URL( f, D ) ) ); const N = tc.n; const p = tc.name.split( '_' );
		const up = p[ 1 ] === 'u', tr = p[ 2 ] === 't', nu = p[ 3 ] === 'n';
		for ( const [ s1, s2, o ] of [ [ 1, N, 0 ], [ N, 1, 0 ], [ -1, -N, N * N - 1 ], [ 2, 2 * N + 3, 5 ] ] ) {
			const A = new Float64Array( o + 3 * N * N + 10 ).fill( NaN );
			for ( let j = 0; j < N; j++ ) for ( let i = 0; i < N; i++ ) if ( ( up ? i < j : i > j ) || ( i === j && nu ) ) A[ o + i * s1 + j * s2 ] = hx( tc.A[ i + N * j ] );
			for ( const sx of [ 1, -1, -2 ] ) {
				const x = new Float64Array( 1 + ( N - 1 ) * Math.abs( sx ) ); const ox = sx < 0 ? ( N - 1 ) * -sx : 0;
				for ( let i = 0; i < N; i++ ) x[ ox + i * sx ] = hx( tc.x0[ i ] );
				k( up ? 'upper' : 'lower', tr ? 'transpose' : 'no-transpose', nu ? 'non-unit' : 'unit', N, A, s1, s2, o, x, sx, ox );
				let d = 0; for ( let i = 0; i < N; i++ ) if ( bits( x[ ox + i * sx ] ) !== bits( hx( tc.x[ i ] ) ) ) d++;
				tot++; if ( d ) { bad++; by[ tc.name ] = ( by[ tc.name ] || 0 ) + 1; }
			}
		}
	}
	if ( name === "old" ) console.log( Object.keys( by ).sort().join( " " ) ); console.log( name, `${bad}/${tot} runs differ;`, `${Object.keys( by ).length}/32 cases have a differing run` );
}
