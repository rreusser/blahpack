// Bit-identity check of dgemm (ticket 0133 conversion: old-base.js is the kernel before it, new is the shipped one) against gfortran -O2 -ffp-contract=off.
// usage: node check.mjs [seed] [variant ...]   (variants: ref old new; default all)
// NONFINITE=1 adds 1% Inf/-Inf/NaN inputs.
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { rng, val, Writer, buildFortran, runFortran, makeStorage, at, usedSet, same, hex, LAYOUTS, ROOT } from '../common.mjs';

const DIR = path.dirname( fileURLToPath( import.meta.url ) );
const VARIANTS = {
	ref: ROOT + '/bench/dgemm-opt/variants/v0-reference.js',
	old: DIR + '/old-base.js',
	new: ROOT + '/lib/blas/dgemm/lib/base.js'
};
const args = process.argv.slice( 2 );
const seed = ( args.length && /^\d+$/.test( args[ 0 ] ) ) ? +args.shift() : 12345;
const which = args.length ? args : [ 'ref', 'old', 'new' ];
const fns = {};
for ( const w of which ) fns[ w ] = ( await import( VARIANTS[ w ] ) ).default;

const TR = [ 'no-transpose', 'transpose' ];
const r = rng( seed );
const SIZES = [];
for ( let s = 0; s <= 33; s++ ) SIZES.push( s );
SIZES.push( 64, 129 );
const SMALL = [ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 13, 17 ];
const SCAL = () => r.pick( [ 0.0, 1.0, -1.0, 0.5, val( r ), ( 2 * r() ) - 1 ] );

const cases = [];
function add( ta, tb, M, N, K, alpha, beta ) {
	cases.push( { ta, tb, M, N, K, alpha, beta, pads: [ r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ), r.pick( [ 0, 1, 3 ] ) ] } );
}
for ( let ta = 0; ta < 2; ta++ ) {
	for ( let tb = 0; tb < 2; tb++ ) {
		for ( const s of SIZES ) {
			add( ta, tb, s, r.pick( SMALL ), r.pick( SMALL ), SCAL(), SCAL() );
			add( ta, tb, r.pick( SMALL ), s, r.pick( SMALL ), SCAL(), SCAL() );
			add( ta, tb, r.pick( SMALL ), r.pick( SMALL ), s, SCAL(), SCAL() );
			add( ta, tb, s, s, s, SCAL(), SCAL() );
		}
		// alpha/beta specials
		for ( const al of [ 0.0, 1.0, -1.0, 0.5, 0.3 ] ) {
			for ( const be of [ 0.0, 1.0, -1.0, 0.5, 0.7 ] ) {
				add( ta, tb, r.int( 1, 9 ), r.int( 1, 9 ), r.int( 1, 9 ), al, be );
				add( ta, tb, r.int( 1, 9 ), r.int( 1, 9 ), 0, al, be );
			}
		}
		// cache-blocking crossings: K over KC=256, M over MC=128, N over NC=64
		for ( const K of [ 255, 256, 257, 300, 513 ] ) add( ta, tb, r.pick( [ 1, 3, 5, 8, 9 ] ), r.pick( [ 1, 4, 7, 9 ] ), K, SCAL(), SCAL() );
		add( ta, tb, 130, 66, 260, 0.7, -1.3 );
		add( ta, tb, 133, 70, 9, -0.5, 0.0 );
		add( ta, tb, 9, 131, 257, 1.0, 1.0 );
		add( ta, tb, 133, 70, 600, 0.7, 0.0 );
		add( ta, tb, 261, 67, 513, -1.1, 0.9 );
		add( ta, tb, 5, 7, 1030, 0.3, 1.0 );
		add( ta, tb, 130, 5, 2100, 1.0, -0.5 );
	}
}

// Logical inputs
for ( const c of cases ) {
	const ar = c.ta ? c.K : c.M; const ac = c.ta ? c.M : c.K;
	const br = c.tb ? c.N : c.K; const bc = c.tb ? c.K : c.N;
	c.A = Array.from( { length: ar }, () => Array.from( { length: ac }, () => val( r ) ) );
	c.B = Array.from( { length: br }, () => Array.from( { length: bc }, () => val( r ) ) );
	c.C = Array.from( { length: c.M }, () => Array.from( { length: c.N }, () => val( r ) ) );
	c.ad = [ ar, ac ]; c.bd = [ br, bc ];
}

// Fortran
const w = new Writer();
w.i32( cases.length );
for ( const c of cases ) {
	const lda = Math.max( 1, c.ad[ 0 ] ) + c.pads[ 0 ];
	const ldb = Math.max( 1, c.bd[ 0 ] ) + c.pads[ 1 ];
	const ldc = Math.max( 1, c.M ) + c.pads[ 2 ];
	const fa = makeStorage( c.ad[ 0 ], c.ad[ 1 ], 'col', 1, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ], 0 );
	const fb = makeStorage( c.bd[ 0 ], c.bd[ 1 ], 'col', 1, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ], 0 );
	const fc = makeStorage( c.M, c.N, 'col', 1, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ], 0 );
	c.ldc = ldc;
	w.i32( c.ta, c.tb, c.M, c.N, c.K, lda, ldb, ldc, fa.buf.length, fb.buf.length, fc.buf.length );
	w.f64( c.alpha, c.beta );
	w.f64arr( fa.buf ); w.f64arr( fb.buf ); w.f64arr( fc.buf );
	c.nc = fc.buf.length;
}
w.save( DIR + '/in.bin' );
const exe = buildFortran( DIR, 'drv.f90', [ 'dgemm', 'lsame', 'xerbla' ] );
const out = runFortran( exe, DIR + '/in.bin', DIR + '/out.bin' );
let p = 0;
for ( const c of cases ) {
	const p0 = p;
	c.F = ( i, j ) => out[ p0 + i + ( j * c.ldc ) ];
	p += c.nc;
}

function branch( c ) {
	let b = ( c.ta ? 'T' : 'N' ) + ( c.tb ? 'T' : 'N' );
	if ( c.alpha === 0 ) b += ' alpha=0';
	else if ( c.K === 0 ) b += ' K=0';
	else if ( c.K > 256 ) b += ' K>256';
	return b;
}

const layoutCombos = ( c ) => {
	const combos = [ [ 'col', 'col', 'col' ], [ 'row', 'row', 'row' ] ];
	for ( let t = 0; t < 2; t++ ) combos.push( [ r.pick( LAYOUTS ), r.pick( LAYOUTS ), r.pick( LAYOUTS ) ] );
	return combos;
};

const results = {};
for ( const name of which ) results[ name ] = {};
let first = {};
for ( const c of cases ) {
	const combos = layoutCombos( c );
	for ( const lay of combos ) {
		for ( const name of which ) {
			const sa = makeStorage( c.ad[ 0 ], c.ad[ 1 ], lay[ 0 ], 1, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ] );
			const sb = makeStorage( c.bd[ 0 ], c.bd[ 1 ], lay[ 1 ], 1, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ] );
			const sc = makeStorage( c.M, c.N, lay[ 2 ], 1, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ] );
			const a0 = sa.buf.slice(); const b0 = sb.buf.slice();
			fns[ name ]( TR[ c.ta ], TR[ c.tb ], c.M, c.N, c.K, c.alpha, sa.buf, sa.s1, sa.s2, sa.off, sb.buf, sb.s1, sb.s2, sb.off, c.beta, sc.buf, sc.s1, sc.s2, sc.off );
			let bad = 0; let ex = null;
			for ( let j = 0; j < c.N; j++ ) for ( let i = 0; i < c.M; i++ ) {
				const x = at( sc, i, j ); const y = c.F( i, j );
				if ( !same( x, y ) ) { bad++; if ( !ex ) ex = `(${i},${j}) js=${hex( x )} f=${hex( y )}`; }
			}
			const used = usedSet( sc );
			for ( let q = 0; q < sc.buf.length; q++ ) if ( !used.has( q ) && sc.buf[ q ] === sc.buf[ q ] ) { bad++; ex = ex || 'poison overwritten'; }
			for ( let q = 0; q < a0.length; q++ ) if ( !same( a0[ q ], sa.buf[ q ] ) || !same( b0[ q ] ?? 0, sb.buf[ q ] ?? 0 ) ) { bad++; ex = ex || 'A/B written'; }
			const br = branch( c );
			const R = results[ name ][ br ] || ( results[ name ][ br ] = { runs: 0, badRuns: 0, badElems: 0, elems: 0 } );
			R.runs++; R.elems += c.M * c.N;
			if ( bad ) { R.badRuns++; R.badElems += bad; if ( !R.ex ) R.ex = `M=${c.M} N=${c.N} K=${c.K} a=${c.alpha} b=${c.beta} lay=${lay}: ${ex}`; }
		}
	}
}
for ( const name of which ) {
	console.log( `== ${name}` );
	let tot = 0; let totBad = 0;
	for ( const [ br, R ] of Object.entries( results[ name ] ).sort() ) {
		tot += R.runs; totBad += R.badRuns;
		console.log( `  ${br.padEnd( 16 )} runs ${String( R.runs ).padStart( 5 )}  mismatching runs ${String( R.badRuns ).padStart( 5 )}  elems ${R.badElems}/${R.elems}${R.ex ? '  e.g. ' + R.ex : ''}` );
	}
	console.log( `  TOTAL runs ${tot}, mismatching ${totBad} (cases ${cases.length})` );
}
