// ZEROS=1 node conv/zsign.mjs [basePath] -- from bench/audit-0133/ztrsm: per branch, results vs gfortran:
// bit diffs, diffs in the sign of a zero both give, and zero/nonzero disagreements.
import * as H from '../../common/harness.mjs';
const path = process.argv[ 2 ] || '../../../../lib/blas/ztrsm/lib/base.js';
const cur = ( await import( path ) ).default;
const tally = {};
function key( k ) {
	return `${k.c.side[ 0 ]}${k.c.uplo[ 0 ]}${k.c.transa === 'no-transpose' ? 'N' : ( k.c.transa === 'transpose' ? 'T' : 'C' )}${k.c.diag === 'unit' ? 'U' : 'N'}`;
}
const LAYS = [ [ 'col', 'col' ], [ 'row', 'neg' ], [ 'strided', 'colpad' ] ];
for ( const seed of [ 1, 2, 3 ] ) {
	const cases = H.buildCases( true, 'sm', seed );
	const F = H.runFortran( './fort', cases, true, `./tmpz${seed}` );
	const r = H.rng( 99 );
	cases.forEach( ( k, idx ) => {
		const t = tally[ key( k ) ] || ( tally[ key( k ) ] = { cases: 0, bitDiff: 0, zeroSign: 0, zeroVsNonzero: 0, layDiff: 0 } );
		t.cases++;
		const ex = F[ idx ];
		let first = null;
		for ( const [ la, lb ] of LAYS ) {
			const b = H.callJS( cur, k, la, lb, true, r );
			const x = H.extract( b.Bs, b.LB, k.M, k.N, 2 );
			if ( !first ) {
				first = x;
				let bd = 0, zs = 0, zn = 0;
				for ( let i = 0; i < x.length; i++ ) {
					if ( Object.is( x[ i ], ex[ i ] ) ) continue;
					bd = 1;
					if ( x[ i ] === 0 && ex[ i ] === 0 ) zs = 1;
					else if ( x[ i ] === 0 || ex[ i ] === 0 ) zn = 1;
				}
				t.bitDiff += bd; t.zeroSign += zs; t.zeroVsNonzero += zn;
			} else if ( !H.bitsEqual( x, first ) ) {
				t.layDiff++;
			}
		}
	} );
}
console.table( Object.entries( tally ).map( ( [ k, t ] ) => ( { branch: k, ...t } ) ) );
