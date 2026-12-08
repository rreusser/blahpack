// Bit-identity check of dsymm variants against gfortran -O2 -ffp-contract=off.
// usage: node check.mjs [seed] [variant ...]   (variants: ref current proto)
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { rng, val, Writer, buildFortran, runFortran, makeStorage, at, usedSet, same, hex, LAYOUTS, ROOT } from '../../dgemm/common.mjs';

const DIR = path.dirname( fileURLToPath( import.meta.url ) );
const VARIANTS = {
	ref: ROOT + '/bench/dsymm-opt/variants/v0-reference.js',
	current: ROOT + '/lib/blas/dsymm/lib/base.js',
	proto: DIR + '/../proto.js',
	conv: DIR + '/base.js',
	lib: ROOT + '/lib/blas/dsymm/lib/base.js'
};
const args = process.argv.slice( 2 );
const seed = ( args.length && /^\d+$/.test( args[ 0 ] ) ) ? +args.shift() : 999;
const which = args.length ? args : [ 'ref', 'current', 'proto' ];
const fns = {};
for ( const w of which ) fns[ w ] = ( await import( VARIANTS[ w ] ) ).default;

const SIDE = [ 'left', 'right' ];
const UPLO = [ 'upper', 'lower' ];
const r = rng( seed );
const SIZES = [];
for ( let s = 0; s <= 33; s++ ) SIZES.push( s );
SIZES.push( 64, 129 );
const SMALL = [ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 13, 17 ];
const SCAL = () => r.pick( [ 0.0, 1.0, -1.0, 0.5, val( r ), ( 2 * r() ) - 1 ] );
const cases = [];
function add( sd, ul, M, N, alpha, beta ) {
	cases.push( { sd, ul, M, N, alpha, beta, pads: [ r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ) ] } );
}
for ( let sd = 0; sd < 2; sd++ ) {
	for ( let ul = 0; ul < 2; ul++ ) {
		for ( const s of SIZES ) {
			add( sd, ul, s, r.pick( SMALL ), SCAL(), SCAL() );
			add( sd, ul, r.pick( SMALL ), s, SCAL(), SCAL() );
			add( sd, ul, s, s, SCAL(), SCAL() );
			add( sd, ul, s, r.pick( SIZES ), SCAL(), SCAL() );
		}
		for ( const al of [ 0.0, 1.0, -1.0, 0.5, 0.3 ] ) for ( const be of [ 0.0, 1.0, -1.0, 0.5, 0.7 ] ) add( sd, ul, r.int( 1, 9 ), r.int( 1, 9 ), al, be );
		// K-panel crossings (KC = 256 in the symmetric dimension), NC = 64 in the other
		for ( const K of [ 255, 257, 300 ] ) add( sd, ul, sd ? r.pick( [ 1, 4, 7 ] ) : K, sd ? K : r.pick( [ 1, 4, 7 ] ), SCAL(), SCAL() );
		add( sd, ul, sd ? 70 : 9, sd ? 9 : 70, 0.7, -1.3 );
		if ( process.env.BIG ) for ( const K of [ 133, 261, 517 ] ) { add( sd, ul, sd ? 70 : K, sd ? K : 70, SCAL(), SCAL() ); add( sd, ul, sd ? 131 : K, sd ? K : 131, 0.3, 0.0 ); }
	}
}
for ( const c of cases ) {
	const ka = c.sd ? c.N : c.M;
	c.ka = ka;
	// full square storage; the triangle not referenced gets values too (must be ignored)
	c.A = Array.from( { length: ka }, () => Array.from( { length: ka }, () => val( r ) ) );
	c.B = Array.from( { length: c.M }, () => Array.from( { length: c.N }, () => val( r ) ) );
	c.C = Array.from( { length: c.M }, () => Array.from( { length: c.N }, () => val( r ) ) );
}
const z0 = ( x ) => x !== x ? 0 : x;
const w = new Writer();
w.i32( cases.length );
for ( const c of cases ) {
	const fa = makeStorage( c.ka, c.ka, 'col', 1, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ], 0 );
	const fb = makeStorage( c.M, c.N, 'col', 1, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ], 0 );
	const fc = makeStorage( c.M, c.N, 'col', 1, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ], 0 );
	c.ldc = fc.s2;
	w.i32( c.sd, c.ul, c.M, c.N, fa.s2, fb.s2, fc.s2, fa.buf.length, fb.buf.length, fc.buf.length );
	w.f64( c.alpha, c.beta );
	w.f64arr( fa.buf ); w.f64arr( fb.buf ); w.f64arr( fc.buf );
	c.nc = fc.buf.length;
}
w.save( DIR + '/in.bin' );
const exe = buildFortran( DIR, 'drv.f90', [ 'dsymm', 'lsame', 'xerbla' ] );
const out = runFortran( exe, DIR + '/in.bin', DIR + '/out.bin' );
let p = 0;
for ( const c of cases ) { const p0 = p; c.F = ( i, j ) => out[ p0 + i + ( j * c.ldc ) ]; p += c.nc; }

function branch( c ) {
	let b = SIDE[ c.sd ] + '/' + UPLO[ c.ul ];
	if ( c.alpha === 0 ) b += ' alpha=0';
	else if ( c.beta === 0 ) b += ' beta=0';
	if ( ( c.sd ? c.N : c.M ) > 256 ) b += ' K>256';
	return b;
}
const results = {};
for ( const name of which ) results[ name ] = {};
for ( const c of cases ) {
	const combos = [ [ 'col', 'col', 'col' ], [ 'row', 'row', 'row' ], [ r.pick( LAYOUTS ), r.pick( LAYOUTS ), r.pick( LAYOUTS ) ], [ r.pick( LAYOUTS ), r.pick( LAYOUTS ), r.pick( LAYOUTS ) ] ];
	for ( const lay of combos ) {
		for ( const name of which ) {
			const sa = makeStorage( c.ka, c.ka, lay[ 0 ], 1, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ] );
			const sb = makeStorage( c.M, c.N, lay[ 1 ], 1, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ] );
			const sc = makeStorage( c.M, c.N, lay[ 2 ], 1, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ] );
			const a0 = sa.buf.slice(); const b0 = sb.buf.slice();
			fns[ name ]( SIDE[ c.sd ], UPLO[ c.ul ], c.M, c.N, c.alpha, sa.buf, sa.s1, sa.s2, sa.off, sb.buf, sb.s1, sb.s2, sb.off, c.beta, sc.buf, sc.s1, sc.s2, sc.off );
			let bad = 0; let ex = null;
			for ( let j = 0; j < c.N; j++ ) for ( let i = 0; i < c.M; i++ ) {
				const x = at( sc, i, j ); const y = c.F( i, j );
				if ( !same( x, y ) ) { bad++; if ( !ex ) ex = `(${i},${j}) js=${hex( x )} f=${hex( y )}`; }
			}
			const used = usedSet( sc );
			for ( let q = 0; q < sc.buf.length; q++ ) if ( !used.has( q ) && sc.buf[ q ] === sc.buf[ q ] ) { bad++; ex = ex || 'poison overwritten'; }
			for ( let q = 0; q < a0.length; q++ ) if ( !same( a0[ q ], sa.buf[ q ] ) ) { bad++; ex = ex || 'A written'; }
			for ( let q = 0; q < b0.length; q++ ) if ( !same( b0[ q ], sb.buf[ q ] ) ) { bad++; ex = ex || 'B written'; }
			const br = branch( c );
			const R = results[ name ][ br ] || ( results[ name ][ br ] = { runs: 0, badRuns: 0, badElems: 0, elems: 0 } );
			R.runs++; R.elems += c.M * c.N;
			if ( bad ) { R.badRuns++; R.badElems += bad; if ( !R.ex ) R.ex = `M=${c.M} N=${c.N} a=${c.alpha} b=${c.beta} lay=${lay}: ${ex}`; }
		}
	}
}
for ( const name of which ) {
	console.log( `== ${name} (seed ${seed})` );
	let tot = 0; let totBad = 0;
	for ( const [ br, R ] of Object.entries( results[ name ] ).sort() ) {
		tot += R.runs; totBad += R.badRuns;
		console.log( `  ${br.padEnd( 26 )} runs ${String( R.runs ).padStart( 5 )}  bad ${String( R.badRuns ).padStart( 5 )}  elems ${R.badElems}/${R.elems}${R.ex ? '  e.g. ' + R.ex : ''}` );
	}
	console.log( `  TOTAL runs ${tot}, mismatching ${totBad} (cases ${cases.length})` );
}
