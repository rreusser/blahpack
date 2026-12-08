// node timing.mjs <kernel> [rounds] [sizes...]  -- interleaved processes, median of rounds; prints a table
import { execFileSync } from 'node:child_process';
const [ kernel, rr = '5', ...sz ] = process.argv.slice( 2 );
const rounds = Number( rr );
const sizes = sz.length ? sz.map( Number ) : [ 8, 32, 128, 512 ];
const modes = [ [ 'upper', 'N' ], [ 'lower', 'N' ], [ 'upper', 'T' ], [ 'lower', 'T' ] ];
const variants = [ 'current', 'proto', 'ref' ];
const dir = `../../../../bench/audit-0133/${kernel}`;
const res = {};
for ( let r = 0; r < rounds; r++ ) {
	for ( const n of sizes ) for ( const [ u, t ] of modes ) {
		const vs = ( r % 2 ) ? [ ...variants ].reverse() : variants;
		for ( const v of vs ) {
			if ( v === 'ref' && n > 256 && r > 2 ) continue; // the reference is slow at 512; 3 samples
			const out = execFileSync( 'node', [ `${dir}/bench.mjs`, v, String( n ), u, t ] ).toString().trim();
			const key = `${n} ${u} ${t}`;
			( ( res[ key ] = res[ key ] || {} )[ v ] = res[ key ][ v ] || [] ).push( Number( out ) );
		}
	}
}
const med = ( a ) => { const b = [ ...a ].sort( ( x, y ) => x - y ); return b[ Math.floor( b.length / 2 ) ]; };
console.log( 'n     uplo  trans   current_us   proto_us    ref_us   proto/current  current/ref' );
for ( const [ k, v ] of Object.entries( res ) ) {
	const [ n, u, t ] = k.split( ' ' );
	const c = med( v.current ), p = med( v.proto ), f = med( v.ref );
	console.log( `${n.padEnd( 5 )} ${u.padEnd( 5 )} ${t.padEnd( 5 )} ${c.toFixed( 2 ).padStart( 11 )} ${p.toFixed( 2 ).padStart( 10 )} ${f.toFixed( 2 ).padStart( 10 )} ${( p / c ).toFixed( 3 ).padStart( 14 )} ${( c / f ).toFixed( 3 ).padStart( 12 )}` );
}
