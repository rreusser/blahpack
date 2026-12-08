// Bit-identity check of zhemm variants against gfortran -O2 -ffp-contract=off.
// usage: node [--import <repo>/bin/exact-mode.mjs] check.mjs [seed] [variant ...]
// Counts bitwise mismatches and value mismatches (tier 2: differ only in the sign of a zero / NaN vs Inf).
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { rng, val, Writer, buildFortran, runFortran, makeStorage, at, usedSet, same, valueSame, hex, LAYOUTS, ROOT } from '../../dgemm/common.mjs';
const Complex128Array = ( await import( ROOT + '/node_modules/@stdlib/array/complex128/lib/index.js' ) ).default;
const Complex128 = ( await import( ROOT + '/node_modules/@stdlib/complex/float64/ctor/lib/index.js' ) ).default;
const mixed = ( await import( ROOT + '/lib/mixed.js' ) ).default;

const DIR = path.dirname( fileURLToPath( import.meta.url ) );
const VARIANTS = {
	ref: ROOT + '/bench/zhemm-opt/variants/v0-reference.js',
	base: ROOT + '/lib/blas/zhemm/lib/base.js',
	old: DIR + '/old.js'
};
const args = process.argv.slice( 2 );
const seed = ( args.length && /^\d+$/.test( args[ 0 ] ) ) ? +args.shift() : 555;
const which = args.length ? args : [ 'ref', 'base' ];
const fns = {};
for ( const w of which ) fns[ w ] = ( await import( VARIANTS[ w ] ) ).default;

const SIDE = [ 'left', 'right' ];
const UPLO = [ 'upper', 'lower' ];
const r = rng( seed );
const SIZES = [];
for ( let s = 0; s <= 33; s++ ) SIZES.push( s );
SIZES.push( 64, 129 );
const SMALL = [ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 13, 17 ];
const cval = () => [ val( r ), val( r ) ];
const SPEC = [ [ 0, 0 ], [ 1, 0 ], [ -1, 0 ], [ 0.5, 0 ], [ 0, 1 ], [ 0.3, -0.7 ] ];
const SCAL = () => ( r() < 0.6 ) ? r.pick( SPEC ) : cval();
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
		}
		for ( const al of SPEC ) for ( const be of SPEC ) add( sd, ul, r.int( 1, 7 ), r.int( 1, 7 ), al, be );
		for ( const K of [ 257, 300, 520 ] ) for ( const o of [ 1, 3, 4, 5, 6 ] ) add( sd, ul, sd ? o : K, sd ? K : o, SCAL(), SCAL() );
		add( sd, ul, sd ? 70 : 300, sd ? 300 : 70, cval(), cval() );
		add( sd, ul, sd ? 33 : 257, sd ? 257 : 33, cval(), [ 0, 0 ] );
		add( sd, ul, sd ? 70 : 9, sd ? 9 : 70, cval(), cval() );
	}
}
for ( const c of cases ) {
	const ka = c.sd ? c.N : c.M;
	c.ka = ka;
	// full square storage; the other triangle and the diagonal's imaginary parts are garbage that must be ignored
	c.A = Array.from( { length: ka }, () => Array.from( { length: ka }, () => [ val( r ), val( r ) * 1e6 + 3 ] ) );
	c.B = Array.from( { length: c.M }, () => Array.from( { length: c.N }, cval ) );
	c.C = Array.from( { length: c.M }, () => Array.from( { length: c.N }, cval ) );
}
const z0 = ( x ) => x !== x ? 0 : x;
const w = new Writer();
w.i32( cases.length );
for ( const c of cases ) {
	const fa = makeStorage( c.ka, c.ka, 'col', 2, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ], 0 );
	const fb = makeStorage( c.M, c.N, 'col', 2, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ], 0 );
	const fc = makeStorage( c.M, c.N, 'col', 2, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ], 0 );
	c.ldc = fc.s2;
	w.i32( c.sd, c.ul, c.M, c.N, fa.s2, fb.s2, fc.s2, fa.buf.length / 2, fb.buf.length / 2, fc.buf.length / 2 );
	w.f64( ...c.alpha, ...c.beta );
	w.f64arr( fa.buf ); w.f64arr( fb.buf ); w.f64arr( fc.buf );
	c.nc = fc.buf.length;
}
w.save( DIR + '/in.bin' );
const exe = buildFortran( DIR, 'drv.f90', [ 'zhemm', 'lsame', 'xerbla' ] );
const out = runFortran( exe, DIR + '/in.bin', DIR + '/out.bin' );
let p = 0;
for ( const c of cases ) { const p0 = p; c.F = ( i, j, k ) => out[ p0 + ( 2 * ( i + ( j * c.ldc ) ) ) + k ]; p += c.nc; }
const isZ = ( z ) => z[ 0 ] === 0 && z[ 1 ] === 0;
function branch( c ) {
	let b = SIDE[ c.sd ] + '/' + UPLO[ c.ul ];
	if ( isZ( c.alpha ) ) b += ' alpha=0';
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
			const sa = makeStorage( c.ka, c.ka, lay[ 0 ], 2, ( i, j ) => c.A[ i ][ j ], c.pads[ 0 ] );
			const sb = makeStorage( c.M, c.N, lay[ 1 ], 2, ( i, j ) => c.B[ i ][ j ], c.pads[ 1 ] );
			const sc = makeStorage( c.M, c.N, lay[ 2 ], 2, ( i, j ) => c.C[ i ][ j ], c.pads[ 2 ] );
			const a0 = sa.buf.slice(); const b0 = sb.buf.slice();
			fns[ name ]( SIDE[ c.sd ], UPLO[ c.ul ], c.M, c.N, new Complex128( ...c.alpha ), cz( sa.buf ), sa.s1, sa.s2, sa.off, cz( sb.buf ), sb.s1, sb.s2, sb.off, new Complex128( ...c.beta ), cz( sc.buf ), sc.s1, sc.s2, sc.off );
			let bad = 0; let vbad = 0; let ex = null; let vex = null;
			for ( let j = 0; j < c.N; j++ ) for ( let i = 0; i < c.M; i++ ) for ( let k = 0; k < 2; k++ ) {
				const x = at( sc, i, j, k ); const y = c.F( i, j, k );
				if ( !same( x, y ) ) { bad++; if ( !ex ) ex = `(${i},${j})${k ? 'im' : 're'} js=${hex( x )} f=${hex( y )}`; }
				if ( !valueSame( x, y ) ) { vbad++; if ( !vex ) vex = `(${i},${j})${k ? 'im' : 're'} js=${hex( x )} f=${hex( y )}`; }
			}
			let other = 0;
			const used = usedSet( sc );
			for ( let q = 0; q < sc.buf.length; q++ ) if ( !used.has( q ) && sc.buf[ q ] === sc.buf[ q ] ) other++;
			for ( let q = 0; q < a0.length; q++ ) if ( !same( a0[ q ], sa.buf[ q ] ) ) other++;
			for ( let q = 0; q < b0.length; q++ ) if ( !same( b0[ q ], sb.buf[ q ] ) ) other++;
			if ( other ) { bad += other; vbad += other; ex = ex || 'storage written'; vex = vex || 'storage written'; }
			const br = branch( c );
			const R = results[ name ][ br ] || ( results[ name ][ br ] = { runs: 0, bad: 0, vbad: 0, badElems: 0, elems: 0 } );
			R.runs++; R.elems += 2 * c.M * c.N;
			if ( bad ) { R.bad++; R.badElems += bad; if ( !R.ex ) R.ex = `M=${c.M} N=${c.N} a=${c.alpha} b=${c.beta} lay=${lay}: ${ex}`; }
			if ( vbad ) { R.vbad++; if ( !R.vex ) R.vex = `M=${c.M} N=${c.N} a=${c.alpha} b=${c.beta} lay=${lay}: ${vex}`; }
		}
	}
}
for ( const name of which ) {
	console.log( `== ${name} (seed ${seed}, ${mixed.exact ? 'exact' : 'componentwise'} mixed arithmetic)` );
	let tot = 0; let totBad = 0; let totV = 0;
	for ( const [ br, R ] of Object.entries( results[ name ] ).sort() ) {
		tot += R.runs; totBad += R.bad; totV += R.vbad;
		console.log( `  ${br.padEnd( 20 )} runs ${String( R.runs ).padStart( 5 )}  bit-mismatch ${String( R.bad ).padStart( 5 )}  value-mismatch ${String( R.vbad ).padStart( 5 )}  doubles ${R.badElems}/${R.elems}${R.vex ? '  value e.g. ' + R.vex : ( R.ex ? '  bits e.g. ' + R.ex : '' )}` );
	}
	console.log( `  TOTAL runs ${tot}, bit-mismatching ${totBad}, value-mismatching ${totV} (cases ${cases.length})` );
}
