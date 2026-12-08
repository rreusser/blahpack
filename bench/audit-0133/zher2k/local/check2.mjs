// Extra cases: K across the strip width (256), zero pairs A(j,l) = B(j,l) = 0 with -0 in C (the reference's skip).
import { runFortran, compare, report } from './harness.mjs';
import { resolve } from 'node:path';
const impls = {};
for ( const p of process.argv.slice( 2 ) ) impls[ p ] = ( await import( resolve( p ) ) ).default;
let s = 99;
const rnd = () => { s = ( s * 16807 ) % 2147483647; return s / 2147483647; };
const cases = [];
for ( const [ N, K ] of [ [ 2, 300 ], [ 5, 255 ], [ 6, 256 ], [ 7, 257 ], [ 9, 513 ], [ 33, 260 ], [ 4, 3 ], [ 5, 4 ], [ 6, 5 ], [ 7, 6 ], [ 8, 7 ], [ 9, 9 ], [ 13, 17 ], [ 28, 5 ], [ 29, 300 ], [ 40, 7 ], [ 41, 9 ] ] ) {
	for ( let up = 0; up < 2; up++ ) for ( let tr = 0; tr < 2; tr++ ) for ( const zp of [ 0, 1, 2, 3 ] ) for ( const [ alpha, beta ] of [ [ [ 0.7, -0.3 ], 0.5 ], [ [ 1, 0 ], 1 ], [ [ 0, 0.625 ], 0 ], [ [ -1, 0 ], -1 ] ] ) {
		const nra = tr ? K : N, ka = tr ? N : K;
		const A = new Float64Array( nra * ka * 2 ), B = new Float64Array( nra * ka * 2 ), C = new Float64Array( N * N * 2 );
		for ( let i = 0; i < A.length; i++ ) { A[ i ] = ( 2 * rnd() ) - 1; B[ i ] = ( 2 * rnd() ) - 1; if ( rnd() < 0.2 ) A[ i ] *= 2 ** 30; }
		for ( let i = 0; i < C.length; i++ ) C[ i ] = ( zp >= 2 ) ? -0 : ( 2 * rnd() ) - 1;
		if ( zp ) {
			// zero pairs: for row r of A, B (no-transpose: A(r,l)), random l
			for ( let t = 0; t < Math.max( 2, ( N * K ) >> 3 ); t++ ) {
				const r = Math.floor( rnd() * N ), l = Math.floor( rnd() * K );
				const p = tr ? ( l + ( r * nra ) ) : ( r + ( l * nra ) );
				A[ 2 * p ] = ( rnd() < 0.5 ) ? 0 : -0; A[ ( 2 * p ) + 1 ] = -0; B[ 2 * p ] = 0; B[ ( 2 * p ) + 1 ] = ( rnd() < 0.5 ) ? 0 : -0;
			}
		}
		if ( zp === 3 ) { for ( let r = 0; r < Math.min( N, 3 ); r++ ) for ( let l = 0; l < K; l++ ) { const p = tr ? ( l + ( r * nra ) ) : ( r + ( l * nra ) ); A[ 2 * p ] = -0; A[ ( 2 * p ) + 1 ] = 0; B[ 2 * p ] = 0; B[ ( 2 * p ) + 1 ] = -0; } }
		cases.push( { up, tr, N, K, alpha, beta, A, B, C, nra, ka, ne: 2, mode: zp } );
	}
}
runFortran( 'zher2k', cases );
report( compare( 'zher2k', cases, impls ) );
