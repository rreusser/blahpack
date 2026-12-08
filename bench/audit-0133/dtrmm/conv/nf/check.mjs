// node check.mjs <kernel> [protoPath] [--quick]
// 1) gfortran vs v0-reference (col-major) and vs current base.js, per branch.
// 2) proto (if given) vs v0 over all layouts, and vs gfortran (col-major).
import * as H from './harness.mjs';

const REPO = '/Users/rreusser/gh/rreusser/blahpack';
const kernel = process.argv[ 2 ];
const protoPath = process.argv[ 3 ] && !process.argv[ 3 ].startsWith( '--' ) ? process.argv[ 3 ] : null;
const complex = kernel[ 0 ] === 'z';
const kind = kernel.includes( 'trsm' ) ? 'sm' : 'mm';
const w = complex ? 2 : 1;
const v0 = ( await import( `${REPO}/bench/${kernel}-opt/variants/v0-reference.js` ) ).default;
const cur = ( await import( `${REPO}/lib/blas/${kernel}/lib/base.js` ) ).default;
const proto = protoPath ? ( await import( protoPath ) ).default : null;
const SCR = `/Users/rreusser/gh/rreusser/blahpack/bench/audit-0133/${kernel}`;

const seeds = [ 1, 2 ];
const tally = {};
function key( k ) {
	return `${k.c.side[ 0 ]}${k.c.uplo[ 0 ]}${k.c.transa === 'no-transpose' ? 'N' : ( k.c.transa === 'transpose' ? 'T' : 'C' )}${k.c.diag === 'unit' ? 'U' : 'N'}`;
}
function bump( k, f, inc ) {
	const t = tally[ key( k ) ] || ( tally[ key( k ) ] = { cases: 0, v0vsF: 0, curvsF: 0, protovsF: 0, protovsV0lay: 0, v0layVsF: 0, nonzeroDiff: 0, nonzeroDiffF: 0, layCases: 0, nonfinite: 0 } );
	t[ f ] += inc;
}
const PAIRS = [ [ 'col', 'col' ], [ 'colpad', 'row' ], [ 'row', 'neg' ], [ 'neg', 'strided' ], [ 'strided', 'colpad' ] ];
let firstFail = null;
function zeroOnly( a, b ) { for ( let i = 0; i < a.length; i++ ) { if ( Object.is( a[ i ], b[ i ] ) ) continue; if ( a[ i ] === 0 && b[ i ] === 0 ) continue; return false; } return true; }
for ( const seed of seeds ) {
	const cases = H.buildCases( complex, kind, seed );
	const F = H.runFortran( `${SCR}/fort`, cases, complex, `${SCR}/tmp${seed}` );
	const r = H.rng( 99 );
	cases.forEach( ( k, idx ) => {
		bump( k, 'cases', 1 );
		const ex = F[ idx ];
		for ( let i = 0; i < ex.length; i++ ) if ( !Number.isFinite( ex[ i ] ) ) { bump( k, 'nonfinite', 1 ); break; }
		const a = H.callJS( v0, k, 'col', 'col', complex, r );
		const x0 = H.extract( a.Bs, a.LB, k.M, k.N, w );
		if ( !H.bitsEqual( x0, ex ) ) bump( k, 'v0vsF', 1 );
		const b = H.callJS( cur, k, 'col', 'col', complex, r );
		if ( !H.bitsEqual( H.extract( b.Bs, b.LB, k.M, k.N, w ), ex ) ) bump( k, 'curvsF', 1 );
		if ( proto ) {
			const c = H.callJS( proto, k, 'col', 'col', complex, r );
			if ( !H.bitsEqual( H.extract( c.Bs, c.LB, k.M, k.N, w ), ex ) ) {
				bump( k, 'protovsF', 1 );
				if ( !zeroOnly( H.extract( c.Bs, c.LB, k.M, k.N, w ), ex ) ) bump( k, 'nonzeroDiffF', 1 );
				if ( !firstFail ) firstFail = { key: key( k ), M: k.M, N: k.N, alpha: k.alpha, ndiff: H.countDiff( H.extract( c.Bs, c.LB, k.M, k.N, w ), ex ) };
			}
			for ( const [ la, lb ] of PAIRS ) {
				const p = H.callJS( proto, k, la, lb, complex, r );
				const q = H.callJS( v0, k, la, lb, complex, r );
				if ( !H.bitsEqual( H.extract( q.Bs, q.LB, k.M, k.N, w ), ex ) ) bump( k, 'v0layVsF', 1 );
				bump( k, 'layCases', 1 );
				if ( !H.bitsEqual( p.Bs, q.Bs ) ) {
					bump( k, 'protovsV0lay', 1 );
					if ( !zeroOnly( p.Bs, q.Bs ) ) bump( k, 'nonzeroDiff', 1 );
					if ( !firstFail ) firstFail = { key: key( k ), M: k.M, N: k.N, alpha: k.alpha, la, lb };
				}
			}
		}
	} );
}
const rows = Object.entries( tally ).map( ( [ k, t ] ) => ( { branch: k, ...t } ) );
console.table( rows );
const tot = rows.reduce( ( s, t ) => { for ( const f in t ) if ( f !== 'branch' ) s[ f ] = ( s[ f ] || 0 ) + t[ f ]; return s; }, {} );
console.log( 'TOTAL', JSON.stringify( tot ) );
if ( firstFail ) console.log( 'first proto mismatch', JSON.stringify( firstFail ) );
