// node bench.mjs <base.js path> <n> <combo|all> <col|row>: median microseconds per call (non-unit, alpha = 0.7+0.3i).
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { Complex128Array, Complex128, rng } from '../../common/harness.mjs';

const fn = ( await import( pathToFileURL( resolve( process.argv[ 2 ] ) ).href ) ).default;
const n = Number( process.argv[ 3 ] );
const combo = process.argv[ 4 ] || 'all';
const row = ( process.argv[ 5 ] === 'row' );
const r = rng( 7 );
const mk = ( up ) => {
	const A = new Float64Array( n * n * 2 );
	for ( let j = 0; j < n; j++ ) for ( let i = 0; i < n; i++ ) for ( let c = 0; c < 2; c++ ) {
		const stored = up ? ( i <= j ) : ( i >= j );
		let v = ( 2 * r() ) - 1;
		if ( stored ) v = ( i === j ) ? ( c === 0 ? 1 + ( 0.1 * r() ) : 0.05 * r() ) : ( v / n );
		A[ ( ( i + ( j * n ) ) * 2 ) + c ] = v;
	}
	return A;
};
const AU = mk( true );
const AL = mk( false );
const B0 = new Float64Array( n * n * 2 );
for ( let i = 0; i < B0.length; i++ ) B0[ i ] = ( 2 * r() ) - 1;
const B = B0.slice();
const TR = { N: 'no-transpose', T: 'transpose', C: 'conjugate-transpose' };
let list = [ 'LUN', 'LLN', 'LUT', 'LLT', 'LUC', 'RUN', 'RLN', 'RUT', 'RLT', 'RLC' ];
if ( combo !== 'all' ) list = [ combo ];
const s1 = row ? n : 1;
const s2 = row ? 1 : n;
const al = new Complex128( 0.7, 0.3 );
const calls = list.map( ( c ) => {
	const A = c[ 1 ] === 'U' ? AU : AL;
	// Row-major: same strides on A (a transposed triangle is still a triangle of the other kind).
	const Ac = new Complex128Array( A.buffer );
	const Bc = new Complex128Array( B.buffer );
	return () => { B.set( B0 ); fn( c[ 0 ] === 'L' ? 'left' : 'right', c[ 1 ] === 'U' ? 'upper' : 'lower', TR[ c[ 2 ] ], 'non-unit', n, n, al, Ac, s1, s2, 0, Bc, s1, s2, 0 ); };
} );
const now = () => { const u = process.cpuUsage(); return ( u.user + u.system ) / 1000; }; // CPU time (ms): steadier on a shared machine
const once = () => { for ( const f of calls ) f(); };
let t0 = now();
let reps = 0;
while ( now() - t0 < 300 ) { once(); reps++; }
const per = ( now() - t0 ) / reps;
const batch = Math.max( 1, Math.round( 40 / per ) );
const res = [];
for ( let t = 0; t < 9; t++ ) {
	t0 = now();
	for ( let k = 0; k < batch; k++ ) once();
	res.push( ( now() - t0 ) / batch / calls.length );
}
res.sort( ( a, b ) => a - b );
console.log( ( res[ 4 ] * 1000 ).toFixed( 3 ) );
