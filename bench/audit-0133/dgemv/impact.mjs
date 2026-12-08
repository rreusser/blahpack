// Which modules citing ticket 0133 (or naming a gemv/symv/hemv kernel near "reorder") reach each kernel transitively.
import fs from 'node:fs';
import { execSync } from 'node:child_process';
const R = '../../../';
const memo = new Map();
function deps( mod ) { // mod like 'lapack/dgeqr2'
	if ( memo.has( mod ) ) return memo.get( mod );
	const out = new Set(); memo.set( mod, out );
	const f = R + 'lib/' + mod + '/lib/base.js';
	if ( !fs.existsSync( f ) ) return out;
	const src = fs.readFileSync( f, 'utf8' );
	for ( const m of src.matchAll( /from '\.\.\/\.\.\/(?:\.\.\/(blas|lapack|arpack)\/)?([a-z0-9_]+)\/lib\/base\.js'/g ) ) {
		const d = ( m[ 1 ] || mod.split( '/' )[ 0 ] ) + '/' + m[ 2 ]; out.add( d ); for ( const e of deps( d ) ) out.add( e );
	}
	return out;
}
const K = [ 'dgemv', 'zgemv', 'dsymv', 'zhemv' ];
const REORD = [ 'dgemv', 'dnrm2', 'dznrm2', 'dsymm', 'dsymv', 'dsyr2k', 'dsyrk', 'dtrmm', 'dtrmv', 'dtrsm', 'dtrsv', 'zgemm', 'zgemv', 'zhemm', 'zhemv', 'zher2k', 'zherk', 'ztrmm', 'ztrsm', 'dgemm' ];
const files = execSync( `grep -rlE "ticket[s]? 0133|0133\\)|\\(0133" ${R}lib/lapack --include=*.js`, { encoding: 'utf8' } ).trim().split( '\n' );
const mods = [ ...new Set( files.map( ( f ) => f.replace( R + 'lib/', '' ).split( '/' ).slice( 0, 2 ).join( '/' ) ) ) ].sort();
const per = Object.fromEntries( K.map( ( k ) => [ k, [] ] ) );
let only = [];
for ( const m of mods ) {
	const d = [ ...deps( m ) ].map( ( x ) => x.split( '/' )[ 1 ] );
	const reord = REORD.filter( ( k ) => d.includes( k ) );
	for ( const k of K ) if ( d.includes( k ) ) per[ k ].push( m.split( '/' )[ 1 ] );
	const mine = reord.filter( ( k ) => K.includes( k ) );
	if ( mine.length && mine.length === reord.length ) only.push( m.split( '/' )[ 1 ] + '(' + mine.join( ',' ) + ')' );
}
console.log( 'modules citing 0133:', mods.length );
for ( const k of K ) console.log( k, per[ k ].length, per[ k ].join( ' ' ) );
console.log( 'reach ONLY these four among reordered kernels:', only.length, only.join( ' ' ) );
for ( const d of fs.readdirSync( R + "lib/lapack" ) ) deps( "lapack/" + d );
for ( const k of K ) { let n = 0; for ( const [ m, d ] of memo ) if ( m.startsWith( 'lapack/' ) && [ ...d ].some( ( x ) => x.endsWith( '/' + k ) ) ) n++; console.log( 'all LAPACK modules reaching', k, 'transitively:', n ); }
