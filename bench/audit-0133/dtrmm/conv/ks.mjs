const v0 = ( await import( '/Users/rreusser/gh/rreusser/blahpack/bench/dtrmm-opt/variants/v0-reference.js' ) ).default;
const ks8 = ( await import( process.argv[2] ) ).default;
let seed = 7; const rnd = () => { seed = ( seed * 1103515245 + 12345 ) % 2147483648; return seed / 2147483648; };
const val = ( e ) => ( rnd() - 0.5 ) * Math.pow( 2, Math.round( ( rnd() - 0.5 ) * 2 * e ) );
let bad = 0, n = 0;
const sizes = process.argv[3] ? JSON.parse( process.argv[3] ) : [[1,1],[5,13],[13,5],[20,20],[33,17],[9,40]];
for ( const side of [ 'left', 'right' ] ) for ( const uplo of [ 'upper', 'lower' ] ) for ( const tr of [ 'no-transpose', 'transpose' ] ) for ( const diag of [ 'unit', 'non-unit' ] ) for ( const [ M, N ] of sizes ) for ( const alpha of [ 0.7364, -1, 1 ] ) {
  const K = side === 'left' ? M : N;
  const A = new Float64Array( K * K ).map( () => val( 12 ) );
  const B = new Float64Array( M * N ).map( () => val( 20 ) );
  const B1 = B.slice(), B2 = B.slice();
  v0( side, uplo, tr, diag, M, N, alpha, A, 1, K, 0, B1, 1, M, 0 );
  ks8( side, uplo, tr, diag, M, N, alpha, A, 1, K, 0, B2, 1, M, 0 );
  // also row-major
  n++;
  for ( let i = 0; i < B1.length; i++ ) if ( !Object.is( B1[ i ], B2[ i ] ) ) { bad++; console.log( side, uplo, tr, diag, M, N, alpha ); break; }
}
console.log( 'cases', n, 'mismatch', bad );
