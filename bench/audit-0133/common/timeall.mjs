// node timeall.mjs <kernel> "<sizes>" [reps] [combo] [alpha] [variants]
import { execFileSync } from 'node:child_process';
const [ , , k, sizes, reps = '5', combo = 'all', alpha = '0.7', vs = 'ref,current,proto' ] = process.argv;
const D = '../../../bench/audit-0133';
const V = vs.split( ',' );
for ( const n of sizes.split( ' ' ) ) {
	const R = {};
	for ( let t = 0; t < Number( reps ); t++ ) for ( const v of V ) ( R[ v ] = R[ v ] || [] ).push( Number( execFileSync( 'node', [ `${D}/${k}/bench.mjs`, v, n, combo, alpha ] ).toString() ) );
	const med = {};
	for ( const v of V ) { const a = R[ v ].sort( ( x, y ) => x - y ); med[ v ] = a[ ( a.length - 1 ) >> 1 ]; }
	let s = `${k} ${combo} a=${alpha} n=${n}`;
	for ( const v of V ) s += ` ${v}=${med[ v ].toFixed( 3 )}`;
	if ( med.ref && med.current ) s += ` cur/ref=${( med.current / med.ref ).toFixed( 3 )}`;
	if ( med.proto && med.current ) s += ` proto/cur=${( med.proto / med.current ).toFixed( 3 )}`;
	console.log( s );
}
