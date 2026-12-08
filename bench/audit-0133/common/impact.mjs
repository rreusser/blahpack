import { readFileSync, readdirSync, existsSync } from 'node:fs';
import { execSync } from 'node:child_process';
const R = '../../../lib';
const mods = {};
for ( const pkg of [ 'blas', 'lapack' ] ) for ( const m of readdirSync( `${R}/${pkg}` ) ) {
	const f = `${R}/${pkg}/${m}/lib/base.js`;
	if ( !existsSync( f ) ) continue;
	const s = readFileSync( f, 'utf8' );
	mods[ m ] = [ ...s.matchAll( /\/(\w+)\/lib\/base\.js/g ) ].map( ( x ) => x[ 1 ] ).filter( ( x ) => x !== m );
}
const memo = {};
function closure( m ) {
	if ( memo[ m ] ) return memo[ m ];
	memo[ m ] = new Set();
	for ( const d of mods[ m ] || [] ) { memo[ m ].add( d ); for ( const e of closure( d ) ) memo[ m ].add( e ); }
	return memo[ m ];
}
const REORD = [ 'dgemv', 'dnrm2', 'dznrm2', 'dsymm', 'dsymv', 'dsyr2k', 'dsyrk', 'dtrmm', 'dtrmv', 'dtrsm', 'dtrsv', 'zgemm', 'zgemv', 'zhemm', 'zhemv', 'zher2k', 'zherk', 'ztrmm', 'ztrsm', 'dgemm' ];
const T = [ 'dtrmm', 'dtrsm', 'ztrmm', 'ztrsm' ];
const cites = execSync( `grep -rl "0133" ${R}/lapack/*/test/ || true` ).toString().trim().split( '\n' ).map( ( p ) => p.split( '/lapack/' )[ 1 ].split( '/' )[ 0 ] );
const uniq = [ ...new Set( cites ) ].sort();
const only = [];
const mixed = [];
for ( const m of uniq ) {
	const c = closure( m );
	const t = T.filter( ( k ) => c.has( k ) || m === k );
	if ( !t.length ) continue;
	const others = REORD.filter( ( k ) => !T.includes( k ) && c.has( k ) );
	( others.length ? mixed : only ).push( `${m} [${t.join( ',' )}]` + ( others.length ? ` +{${others.join( ',' )}}` : '' ) );
}
console.log( 'cites 0133:', uniq.length );
console.log( 'depend on trmm/trsm and no other reordered kernel:', only.length ); console.log( only.join( '\n' ) );
console.log( 'depend on trmm/trsm plus other reordered kernels:', mixed.length ); console.log( mixed.join( '\n' ) );
for ( const k of T ) { let n = 0; for ( const m in mods ) if ( closure( m ).has( k ) ) n++; console.log( k, 'transitive dependents:', n ); }
