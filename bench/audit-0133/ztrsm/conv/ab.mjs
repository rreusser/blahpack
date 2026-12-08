// node ab.mjs n combo[:row] rounds -> per-round paired ratio new/old (median), mins
import { Complex128Array, Complex128, rng } from '../../common/harness.mjs';
const old = ( await import( './old-base.js' ) ).default;
const nw = ( await import( '../../../../lib/blas/ztrsm/lib/base.js' ) ).default;
const n = +process.argv[ 2 ];
const [ c, lay ] = process.argv[ 3 ].split( ':' );
const rounds = +( process.argv[ 4 ] || 15 );
const ROW = lay === 'row';
const r = rng( 7 );
const mk = ( up ) => { const A = new Float64Array( 2 * n * n ); for ( let j = 0; j < n; j++ ) for ( let i = 0; i < n; i++ ) for ( let q = 0; q < 2; q++ ) { const st = up ? i <= j : i >= j; let v = 2 * r() - 1; if ( st ) v = i === j ? ( q === 0 ? 1 + 0.1 * r() : 0.05 * r() ) : v / n; A[ 2 * ( i + j * n ) + q ] = v; } return A; };
const A = mk( c[ 1 ] === 'U' );
const B0 = new Float64Array( 2 * n * n ).map( () => 2 * r() - 1 );
const B = B0.slice();
const Ac = new Complex128Array( A.buffer ), Bc = new Complex128Array( B.buffer );
const al = new Complex128( 0.7, 0.3 );
const T = { N: 'no-transpose', T: 'transpose', C: 'conjugate-transpose' };
const args = [ c[ 0 ] === 'L' ? 'left' : 'right', c[ 1 ] === 'U' ? 'upper' : 'lower', T[ c[ 2 ] ], 'non-unit', n, n, al, Ac ];
const call = ( f ) => { B.set( B0 ); if ( ROW ) f( ...args, n, 1, 0, Bc, n, 1, 0 ); else f( ...args, 1, n, 0, Bc, 1, n, 0 ); };
const reps = Math.max( 1, Math.round( 2e7 / ( n * n * n * 4 ) ) );
const time = ( f ) => { const t = performance.now(); for ( let k = 0; k < reps; k++ ) call( f ); return ( performance.now() - t ) / reps; };
for ( let w = 0; w < 15; w++ ) { time( old ); time( nw ); }
const ro = [], rn = [], rat = [];
for ( let k = 0; k < rounds; k++ ) { const a = time( old ), b = time( nw ); ro.push( a ); rn.push( b ); rat.push( b / a ); }
const med = ( x ) => x.slice().sort( ( p, q ) => p - q )[ x.length >> 1 ];
console.log( `n=${n} ${process.argv[ 3 ]} old(min)=${( Math.min( ...ro ) * 1000 ).toFixed( 1 )}us new(min)=${( Math.min( ...rn ) * 1000 ).toFixed( 1 )}us min-ratio=${( Math.min( ...rn ) / Math.min( ...ro ) ).toFixed( 3 )} median-paired=${med( rat ).toFixed( 3 )}` );
