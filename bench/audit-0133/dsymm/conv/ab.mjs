// Paired in-process A/B: node ab.mjs <a> <b> <n> <op> <layout> [trials]
const D = new URL( './', import.meta.url ).pathname;
const [ va, vb, ns, su, layout = 'col', tr = '15' ] = process.argv.slice( 2 );
const f = { a: ( await import( D + va + '.js' ) ).default, b: ( await import( D + vb + '.js' ) ).default };
const n = +ns;
const side = su[ 0 ] === 'L' ? 'left' : 'right';
const uplo = su[ 1 ] === 'U' ? 'upper' : 'lower';
let s = 1;
const rand = ( k ) => { const a = new Float64Array( k ); for ( let i = 0; i < k; i++ ) { s = ( s * 16807 ) % 2147483647; a[ i ] = ( s / 2147483647 ) - 0.5; } return a; };
const A = rand( n * n ); const B = rand( n * n ); const C0 = rand( n * n ); const C = C0.slice();
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const run = ( g ) => g( side, uplo, n, n, 0.7, A, s1, s2, 0, B, s1, s2, 0, 0.9, C, s1, s2, 0 );
function time( g, per ) { C.set( C0 ); const t0 = performance.now(); for ( let r = 0; r < per; r++ ) run( g ); return ( performance.now() - t0 ) * 1000 / per; }
let t0 = performance.now(); let reps = 0;
while ( performance.now() - t0 < 300 ) { run( f.a ); run( f.b ); reps++; }
const per = Math.max( 1, Math.round( reps * 20 / ( performance.now() - t0 ) ) );
const ratios = []; const ta = []; const tb = [];
for ( let k = 0; k < +tr; k++ ) { const x = time( f.a, per ); const y = time( f.b, per ); ta.push( x ); tb.push( y ); ratios.push( y / x ); }
const med = ( a ) => a.slice().sort( ( p, q ) => p - q )[ a.length >> 1 ];
console.log( `${n} ${su} ${layout} ${va} ${med( ta ).toPrecision( 4 )} ${vb} ${med( tb ).toPrecision( 4 )} ratio ${med( ratios ).toFixed( 3 )}` );
