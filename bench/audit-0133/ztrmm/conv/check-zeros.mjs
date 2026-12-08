// Bit identity against gfortran with exact zeros, signed zeros, integer data (exact zero results), real-only and
// imaginary-only entries, tiny (underflowing) values, and with NONFINITE=1 also Inf and NaN.
// Run from bench/audit-0133/common: [NONFINITE=1] node ../ztrmm/conv/check-zeros.mjs [basePath]
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import * as H from '../../common/harness.mjs';

const path = process.argv[ 2 ] || '../../../lib/blas/ztrmm/lib/base.js';
const fn = ( await import( pathToFileURL( resolve( path ) ).href ) ).default;
const r = H.rng( 11 );
const NF = !!process.env.NONFINITE;
function part() {
	const u = r();
	if ( u < 0.25 ) return ( r() < 0.5 ) ? 0.0 : -0.0;
	if ( u < 0.6 ) return Math.floor( r() * 5 ) - 2;
	if ( u < 0.65 ) return ( r() < 0.5 ? -1 : 1 ) * ( 2 ** -1074 ) * Math.floor( 1 + ( r() * 3 ) );
	if ( NF && u < 0.67 ) return ( r() < 0.5 ) ? Infinity : NaN;
	return ( r() - 0.5 ) * ( 2 ** ( Math.floor( r() * 20 ) - 10 ) );
}
function val( X, k ) {
	const u = r();
	if ( u < 0.3 ) { X[ k ] = ( r() < 0.5 ) ? 0.0 : -0.0; X[ k + 1 ] = ( r() < 0.5 ) ? 0.0 : -0.0; return; }
	X[ k ] = part();
	X[ k + 1 ] = part();
}
function genA( K, uplo, diag ) {
	const A = new Float64Array( K * K * 2 ).fill( NaN );
	for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) {
		const stored = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
		if ( !stored || ( i === j && diag === 'unit' ) ) continue;
		val( A, 2 * ( i + ( j * K ) ) );
	}
	return A;
}
function genB( M, N ) {
	const B = new Float64Array( M * N * 2 );
	for ( let k = 0; k < B.length; k += 2 ) val( B, k );
	return B;
}
const ALPHAS = [ [ 1, 0 ], [ -1, 0 ], [ 0, 1 ], [ 0.5, 0 ], [ 2, -1 ], [ 0.7364589123091, -1.3192385127 ], [ 1e-300, 0 ], [ -0.0, 0.0 ] ];
const SIZES = [ [ 1, 1 ], [ 2, 3 ], [ 3, 2 ], [ 4, 4 ], [ 5, 7 ], [ 7, 5 ], [ 8, 9 ], [ 17, 6 ], [ 6, 17 ], [ 3, 259 ], [ 66, 260 ] ];
const cases = [];
for ( let rep = 0; rep < 3; rep++ ) {
	for ( const c of H.combos( true ) ) {
		for ( const alpha of ALPHAS ) {
			for ( const [ M, N ] of SIZES ) {
				if ( M * N > 1000 && ( rep > 0 || alpha[ 0 ] !== 1 ) ) continue;
				const K = c.side === 'left' ? M : N;
				cases.push( { c, M, N, alpha, A: genA( K, c.uplo, c.diag ), B: genB( M, N ) } );
			}
		}
	}
}
const F = H.runFortran( '../ztrmm/fort', cases, true, '../ztrmm/tmpZ' );
let bad = 0;
let lay = 0;
let nanPayload = 0; // differ only in a NaN's sign or payload (Object.is treats every NaN as equal)
const tally = {};
cases.forEach( ( k, i ) => {
	const a = H.callJS( fn, k, 'col', 'col', true, r );
	const X = H.extract( a.Bs, a.LB, k.M, k.N, 2 );
	if ( !H.bitsEqual( X, F[ i ] ) ) {
		let nanOnly = true;
		for ( let q = 0; q < X.length; q++ ) if ( !Object.is( X[ q ], F[ i ][ q ] ) ) nanOnly = false;
		if ( nanOnly ) { nanPayload += 1; return; }
		bad += 1;
		const key = k.c.side[ 0 ] + k.c.uplo[ 0 ] + k.c.transa[ 0 ] + k.c.diag[ 0 ];
		tally[ key ] = ( tally[ key ] || 0 ) + 1;
	}
	for ( const [ la, lb ] of [ [ 'row', 'neg' ], [ 'strided', 'colpad' ] ] ) {
		const b = H.callJS( fn, k, la, lb, true, r );
		if ( !H.bitsEqual( H.extract( b.Bs, b.LB, k.M, k.N, 2 ), F[ i ] ) ) {
			lay += 1;
		}
	}
} );
console.log( `cases ${cases.length}, NaN-bits-only ${nanPayload}, col-major mismatches ${bad}, layout mismatches ${lay}`, JSON.stringify( tally ) );
