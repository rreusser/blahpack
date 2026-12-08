// Bit identity against gfortran on sizes past the right side's strip (KC = 256 terms, JC = 64 columns).
// Run from bench/audit-0133/common: node ../ztrmm/conv/check-large.mjs [basePath]
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import * as H from '../../common/harness.mjs';

const path = process.argv[ 2 ] || '../../../lib/blas/ztrmm/lib/base.js';
const fn = ( await import( pathToFileURL( resolve( path ) ).href ) ).default;
const r = H.rng( 7 );
const cases = [];
const SIZES = [ [ 3, 259 ], [ 5, 260 ], [ 66, 300 ], [ 131, 515 ], [ 1, 513 ], [ 300, 4 ], [ 259, 3 ] ];
for ( const c of H.combos( true ) ) {
	for ( const alpha of [ [ 0.736, -1.319 ], [ 1, 0 ] ] ) {
		for ( const [ M, N ] of SIZES ) {
			const K = c.side === 'left' ? M : N;
			cases.push( { c, M, N, alpha, A: H.genA( r, K, c.uplo, c.diag, 'mm', true ), B: H.genB( r, M, N, true ) } );
		}
	}
}
const F = H.runFortran( '../ztrmm/fort', cases, true, '../ztrmm/tmpL' );
let bad = 0;
let lay = 0;
cases.forEach( ( k, i ) => {
	const a = H.callJS( fn, k, 'col', 'col', true, r );
	if ( !H.bitsEqual( H.extract( a.Bs, a.LB, k.M, k.N, 2 ), F[ i ] ) ) {
		bad += 1;
		console.log( 'mismatch', k.c, k.M, k.N, k.alpha );
	}
	for ( const [ la, lb ] of [ [ 'row', 'neg' ], [ 'strided', 'colpad' ] ] ) {
		const b = H.callJS( fn, k, la, lb, true, r );
		if ( !H.bitsEqual( H.extract( b.Bs, b.LB, k.M, k.N, 2 ), F[ i ] ) ) {
			lay += 1;
		}
	}
} );
console.log( `cases ${cases.length}, col-major mismatches ${bad}, layout mismatches ${lay}` );
