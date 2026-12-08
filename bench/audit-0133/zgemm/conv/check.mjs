// Bit-identity check of zgemm variants against gfortran -O2 -ffp-contract=off.
// usage: node check.mjs [seed] [variant ...]   (variants: ref current proto)
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { rng, val, Writer, buildFortran, runFortran, makeStorage, at, usedSet, same, hex, LAYOUTS, ROOT } from '../../dgemm/common.mjs';
const Complex128Array = ( await import( ROOT + '/node_modules/@stdlib/array/complex128/lib/index.js' ) ).default;
const Complex128 = ( await import( ROOT + '/node_modules/@stdlib/complex/float64/ctor/lib/index.js' ) ).default;

const DIR = path.dirname( fileURLToPath( import.meta.url ) );
const VARIANTS = {
	ref: ROOT + '/bench/zgemm-opt/variants/v0-reference.js',
	current: ROOT + '/lib/blas/zgemm/lib/base.js',
	old: DIR + '/old-base.js', proto: DIR + '/../proto.js', 'ref-fixed': DIR + '/ref-fixed.js'
};
const args = process.argv.slice( 2 );
const seed = ( args.length && /^\d+$/.test( args[ 0 ] ) ) ? +args.shift() : 777;
const which = args.length ? args : [ 'ref', 'current', 'proto' ];
const fns = {};
for ( const w of which ) fns[ w ] = ( await import( VARIANTS[ w ] ) ).default;

const TR = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
const TC = 'NTC';
const r = rng( seed );
const SIZES = [];
for ( let s = 0; s <= 33; s++ ) SIZES.push( s );
SIZES.push( 64, 129 );
const SMALL = [ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 13, 17 ];
const cval = () => [ val( r ), val( r ) ];
const SPEC = [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0, 1 ], [ 0.3, -0.7 ] ];
const SCAL = () => ( r() < 0.6 ) ? r.pick( SPEC ) : cval();

const cases = [];
function add( ta, tb, M, N, K, alpha, beta ) {
	cases.push( { ta, tb, M, N, K, alpha, beta, pads: [ r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ) ] } );
}
for ( let ta = 0; ta < 3; ta++ ) {
	for ( let tb = 0; tb < 3; tb++ ) {
		for ( const s of SIZES ) {
			add( ta, tb, s, r.pick( SMALL ), r.pick( SMALL ), SCAL(), SCAL() );
			add( ta, tb, r.pick( SMALL ), s, r.pick( SMALL ), SCAL(), SCAL() );
			add( ta, tb, r.pick( SMALL ), r.pick( SMALL ), s, SCAL(), SCAL() );
			if ( s < 40 || s === 64 ) add( ta, tb, s, s, s, SCAL(), SCAL() );
		}
		for ( const al of SPEC ) {
			for ( const be of SPEC ) {
				add( ta, tb, r.int( 1, 7 ), r.int( 1, 7 ), r.int( 1, 7 ), al, be );
				add( ta, tb, r.int( 1, 7 ), r.int( 1, 7 ), 0, al, be );
			}
		}
		for ( const K of [ 255, 257, 300, 1023, 1024, 1025, 2049 ] ) add( ta, tb, r.pick( [ 1, 3, 4, 5 ] ), r.pick( [ 1, 2, 5 ] ), K, SCAL(), SCAL() );
		add( ta, tb, 130, 9, 7, cval(), cval() );
		add( ta, tb, 5, 66, 9, cval(), [ 0, 0 ] );
	}
}
for ( const c of cases ) {
	const ar = c.ta ? c.K : c.M; const ac = c.ta ? c.M : c.K;
	const br = c.tb ? c.N : c.K; const bc = c.tb ? c.K : c.N;
	c.A = Array.from( { length: ar }, () => Array.from( { length: ac }, cval ) );
	c.B = Array.from( { length: br }, () => Array.from( { length: bc }, cval ) );
	c.C = Array.from( { length: c.M }, () => Array.from( { length: c.N }, cval ) );
	c.ad = [ ar, ac ]; c.bd = [ br, bc ];
}
const z0 = ( x ) => x !== x ? 0 : x;
const w = new Writer();
w.i32( cases.length );
for ( const c of cases ) {
	const fa = makeStorage( c.ad[ 0 ], c.ad[ 1 ], 'col', 2, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ], 0 );
	const fb = makeStorage( c.bd[ 0 ], c.bd[ 1 ], 'col', 2, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ], 0 );
	const fc = makeStorage( c.M, c.N, 'col', 2, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ], 0 );
	c.ldc = fc.s2;
	w.i32( c.ta, c.tb, c.M, c.N, c.K, fa.s2, fb.s2, fc.s2, fa.buf.length / 2, fb.buf.length / 2, fc.buf.length / 2 );
	w.f64( ...c.alpha, ...c.beta );
	w.f64arr( fa.buf ); w.f64arr( fb.buf ); w.f64arr( fc.buf );
	c.nc = fc.buf.length;
}
w.save( DIR + '/in.bin' );
const exe = buildFortran( DIR, 'drv.f90', [ 'zgemm', 'lsame', 'xerbla' ] );
const out = runFortran( exe, DIR + '/in.bin', DIR + '/out.bin' );
let p = 0;
for ( const c of cases ) {
	const p0 = p;
	c.F = ( i, j, k ) => out[ p0 + ( 2 * ( i + ( j * c.ldc ) ) ) + k ];
	p += c.nc;
}
const isZ = ( z ) => z[ 0 ] === 0 && z[ 1 ] === 0;
function branch( c ) {
	let b = TC[ c.ta ] + TC[ c.tb ];
	if ( isZ( c.alpha ) ) b += ' alpha=0';
	else if ( c.K === 0 ) b += ' K=0';
	else if ( isZ( c.beta ) ) b += ' beta=0';
	return b;
}
const cz = ( buf ) => new Complex128Array( buf.buffer );
const results = {};
for ( const name of which ) results[ name ] = {};
for ( const c of cases ) {
	const combos = [ [ 'col', 'col', 'col' ], [ 'row', 'row', 'row' ], [ r.pick( LAYOUTS ), r.pick( LAYOUTS ), r.pick( LAYOUTS ) ], [ r.pick( LAYOUTS ), r.pick( LAYOUTS ), r.pick( LAYOUTS ) ] ];
	for ( const lay of combos ) {
		for ( const name of which ) {
			const sa = makeStorage( c.ad[ 0 ], c.ad[ 1 ], lay[ 0 ], 2, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ] );
			const sb = makeStorage( c.bd[ 0 ], c.bd[ 1 ], lay[ 1 ], 2, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ] );
			const sc = makeStorage( c.M, c.N, lay[ 2 ], 2, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ] );
			const a0 = sa.buf.slice(); const b0 = sb.buf.slice();
			fns[ name ]( TR[ c.ta ], TR[ c.tb ], c.M, c.N, c.K, new Complex128( ...c.alpha ), cz( sa.buf ), sa.s1, sa.s2, sa.off, cz( sb.buf ), sb.s1, sb.s2, sb.off, new Complex128( ...c.beta ), cz( sc.buf ), sc.s1, sc.s2, sc.off );
			let bad = 0; let ex = null;
			for ( let j = 0; j < c.N; j++ ) for ( let i = 0; i < c.M; i++ ) for ( let k = 0; k < 2; k++ ) {
				const x = at( sc, i, j, k ); const y = c.F( i, j, k );
				if ( !same( x, y ) ) { bad++; if ( !ex ) ex = `(${i},${j})${k ? 'im' : 're'} js=${hex( x )} f=${hex( y )}`; }
			}
			const used = usedSet( sc );
			for ( let q = 0; q < sc.buf.length; q++ ) if ( !used.has( q ) && sc.buf[ q ] === sc.buf[ q ] ) { bad++; ex = ex || 'poison overwritten'; }
			for ( let q = 0; q < a0.length; q++ ) if ( !same( a0[ q ], sa.buf[ q ] ) ) { bad++; ex = ex || 'A written'; }
			for ( let q = 0; q < b0.length; q++ ) if ( !same( b0[ q ], sb.buf[ q ] ) ) { bad++; ex = ex || 'B written'; }
			const br = branch( c );
			const R = results[ name ][ br ] || ( results[ name ][ br ] = { runs: 0, badRuns: 0, badElems: 0, elems: 0 } );
			R.runs++; R.elems += 2 * c.M * c.N;
			if ( bad ) { R.badRuns++; R.badElems += bad; if ( !R.ex ) R.ex = `M=${c.M} N=${c.N} K=${c.K} a=${c.alpha} b=${c.beta} lay=${lay}: ${ex}`; }
		}
	}
}
for ( const name of which ) {
	console.log( `== ${name} (seed ${seed})` );
	let tot = 0; let totBad = 0;
	for ( const [ br, R ] of Object.entries( results[ name ] ).sort() ) {
		tot += R.runs; totBad += R.badRuns;
		console.log( `  ${br.padEnd( 12 )} runs ${String( R.runs ).padStart( 5 )}  bad ${String( R.badRuns ).padStart( 5 )}  doubles ${R.badElems}/${R.elems}${R.ex ? '  e.g. ' + R.ex : ''}` );
	}
	console.log( `  TOTAL runs ${tot}, mismatching ${totBad} (cases ${cases.length})` );
}
