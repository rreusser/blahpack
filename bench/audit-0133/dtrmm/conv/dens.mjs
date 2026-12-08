const v0 = ( await import( '/Users/rreusser/gh/rreusser/blahpack/bench/dtrmm-opt/variants/v0-reference.js' ) ).default;
const mut = ( await import( process.argv[2] ) ).default;
for ( const p0 of [ 0.6, 0.7, 0.8, 0.9 ] ) {
 let seed = 11; const rnd = () => { seed = ( seed * 1103515245 + 12345 ) % 2147483648; return seed / 2147483648; };
 const pick = () => { const s = rnd() < 0.5 ? -1 : 1; const u = rnd(); return u < p0 ? s * 0 : ( u < (1+p0)/2 ? s : 2 * s ); };
 let hits = 0, tot = 0;
 for ( let rep = 0; rep < 20; rep++ ) for ( const side of [ 'left', 'right' ] ) for ( const uplo of [ 'upper', 'lower' ] ) for ( const tr of [ 'no-transpose' , 'transpose'] ) for ( const diag of [ 'unit', 'non-unit' ] ) {
  const M = side === 'left' ? 11 : 6, N = side === 'left' ? 6 : 11, K = side === 'left' ? M : N;
  const A = new Float64Array( K * K ).map( pick ); const B = new Float64Array( M * N ).map( pick );
  const B1 = B.slice(), B2 = B.slice(); v0( side, uplo, tr, diag, M, N, -1, A, 1, K, 0, B1, 1, M, 0 ); mut( side, uplo, tr, diag, M, N, -1, A, 1, K, 0, B2, 1, M, 0 );
  tot++; for ( let i = 0; i < B1.length; i++ ) if ( !Object.is( B1[ i ], B2[ i ] ) ) { hits++; break; }
 }
 console.log( p0, hits, tot );
}
