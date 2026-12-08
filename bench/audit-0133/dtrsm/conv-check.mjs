// node conv-check.mjs [basePath] : base.js vs gfortran. Converted branches bit for bit;
// (L,lower,T) and (R,lower,N): zero results' signs exact, nonzero to 1e-12 rel.
// Also: every layout gives the col-major bits. Run with ZEROS=1 for zero-heavy data.
import * as H from '../common/harness.mjs';
const path = process.argv[ 2 ] || '../../../lib/blas/dtrsm/lib/base.js';
const fn = ( await import( path ) ).default;
const tally = {};
const LAY = [ [ 'colpad', 'row' ], [ 'row', 'neg' ], [ 'neg', 'strided' ], [ 'strided', 'colpad' ] ];
let first = null;
for ( const seed of [ 1, 2 ] ) {
	const cases = H.buildCases( false, 'sm', seed );
	if ( process.env.ZH ) {
		// Zero-heavy data: small integers, half zeros (both signs), diagonal +-1/+-2.
		const q = H.rng( 1000 + seed );
		const zv = () => { const u = q(); if ( u < 0.5 ) return ( q() < 0.5 ) ? 0.0 : -0.0; return ( q() < 0.5 ? -1 : 1 ) * Math.floor( 1 + ( q() * 3 ) ); };
		for ( const k of cases ) {
			const K = k.c.side === 'left' ? k.M : k.N;
			for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) {
				const p = i + ( j * K );
				if ( Number.isNaN( k.A[ p ] ) ) continue;
				k.A[ p ] = ( i === j ) ? ( ( q() < 0.5 ? -1 : 1 ) * ( q() < 0.5 ? 1 : 2 ) ) : zv();
			}
			for ( let i = 0; i < k.B.length; i++ ) k.B[ i ] = zv();
			if ( k.alpha[ 0 ] === 0.7364589123091 ) k.alpha = [ -2, 0 ];
		}
	}
	const F = H.runFortran( './fort', cases, false, `./tmpc${seed}` );
	const r = H.rng( 5 );
	cases.forEach( ( k, idx ) => {
		const key = k.c.side[ 0 ] + k.c.uplo[ 0 ] + ( k.c.transa === 'no-transpose' ? 'N' : 'T' ) + ( k.c.diag === 'unit' ? 'U' : 'N' );
		const kept = k.c.uplo === 'lower' && ( k.c.side === 'left' ) !== ( k.c.transa === 'no-transpose' );
		const t = tally[ key ] || ( tally[ key ] = { cases: 0, bitDiff: 0, zeroSign: 0, bigDiff: 0, layDiff: 0, zeros: 0 } );
		t.cases++;
		const ex = F[ idx ];
		const a = H.callJS( fn, k, 'col', 'col', false, r );
		const x = H.extract( a.Bs, a.LB, k.M, k.N, 1 );
		let scale = 0;
		for ( const v of ex ) scale = Math.max( scale, Math.abs( v ) );
		let bd = false; let zs = false; let bg = false;
		for ( let i = 0; i < ex.length; i++ ) {
			if ( ex[ i ] === 0 ) t.zeros++;
			if ( Object.is( ex[ i ], x[ i ] ) ) continue;
			bd = true;
			if ( ex[ i ] === 0 && x[ i ] === 0 ) zs = true;
			else if ( !( Math.abs( ex[ i ] - x[ i ] ) <= 1e-12 * scale ) ) bg = true;
		}
		if ( bd ) t.bitDiff++;
		if ( zs ) t.zeroSign++;
		if ( bg ) t.bigDiff++;
		if ( ( !kept && bd ) || zs || bg ) { if ( !first ) first = { key, M: k.M, N: k.N, alpha: k.alpha[ 0 ], zs, bg }; }
		for ( const [ la, lb ] of LAY ) {
			const b = H.callJS( fn, k, la, lb, false, r );
			const y = H.extract( b.Bs, b.LB, k.M, k.N, 1 );
			let pad = true;
			const inB = new Set();
			for ( let j = 0; j < k.N; j++ ) for ( let i = 0; i < k.M; i++ ) inB.add( b.LB.off + ( i * b.LB.s1 ) + ( j * b.LB.s2 ) );
			for ( let i = 0; i < b.Bs.length; i++ ) if ( !inB.has( i ) && !Number.isNaN( b.Bs[ i ] ) ) pad = false;
			if ( !H.bitsEqual( x, y ) || !pad ) { t.layDiff++; if ( !first ) first = { key, M: k.M, N: k.N, la, lb, pad }; }
		}
	} );
}
console.table( tally );
const tot = {};
for ( const t of Object.values( tally ) ) for ( const f in t ) tot[ f ] = ( tot[ f ] || 0 ) + t[ f ];
console.log( 'TOTAL', JSON.stringify( tot ) );
console.log( 'first failure', JSON.stringify( first ) );
