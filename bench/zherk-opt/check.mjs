// Correctness gate: the shipped kernel (lib/blas/zherk/lib/base.js) vs v0-reference for zherk over a case matrix
// spanning uplo, trans (no-transpose = A*A^H, conjugate-transpose = A^H*A),
// layouts (col/row/general, for A and C independently), sizes with tile
// remainders, real alpha/beta in {0,1,general}, offsets, and GARBAGE imaginary
// parts injected on the stored diagonal of C (the diagonal is real by
// construction — the kernel must ignore any stored imag there).
//
// The kernel keeps the reference's order of operations on both branches
// (ticket 0133), so the comparison is bit for bit (NaN matches NaN) over the
// FULL C storage, which also proves the opposite triangle is never touched.
// K = 257 crosses the no-transpose kernel's K-strip of 256.
//
// Usage: node check.mjs [variant-file ...]   (default: the shipped kernel)
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import v0 from './variants/v0-reference.js';


function randz( nc ) {
	const buf = new Float64Array( 2 * Math.max( 1, nc ) );
	for ( let i = 0; i < buf.length; i++ ) buf[ i ] = ( 2.0 * Math.random() ) - 1.0;
	return new Complex128Array( buf );
}

function flat( c ) {
	return new Float64Array( c.buffer, c.byteOffset, c.length * 2 );
}

// Stride combos for an R×S matrix (complex elements): col-major, row-major, gen.
const combos = ( R, S ) => [
	{ s1: 1, s2: Math.max( R, 1 ), tag: 'col' },
	{ s1: Math.max( S, 1 ), s2: 1, tag: 'row' },
	{ s1: 2, s2: ( 2 * Math.max( R, 1 ) ) + 3, tag: 'gen' }
];

// Size (in complex elements) needed for an R×S view with the given strides/offset.
const sizeOf = ( R, S, s1, s2, off ) => off + ( R > 0 ? ( R - 1 ) * Math.abs( s1 ) : 0 ) + ( S > 0 ? ( S - 1 ) * Math.abs( s2 ) : 0 ) + 3;

const dims = [ 0, 1, 2, 3, 4, 5, 7, 8, 17, 64 ];
const alphabeta = [ [ 1.0, 0.0 ], [ 0.7, 0.3 ], [ 0.0, 0.3 ], [ 1.0, 1.0 ], [ -0.2, 0.0 ], [ 0.0, 1.0 ] ];

function check( v1 ) {
	let ncases = 0;
	let failures = 0;
	let firstFail = null;
	for ( const N of dims ) {
		for ( const K of [ ...dims, 257 ] ) {
			for ( const uplo of [ 'upper', 'lower' ] ) {
				for ( const trans of [ 'no-transpose', 'conjugate-transpose' ] ) {
					// A dims: N×K (no-transpose) or K×N (conjugate-transpose)
					const RA = ( trans === 'no-transpose' ) ? N : K;
					const SA = ( trans === 'no-transpose' ) ? K : N;
					for ( const la of combos( RA, SA ) ) {
						for ( const lc of combos( N, N ) ) {
							for ( const [ alpha, beta ] of alphabeta ) {
								const oa = 2;
								const oc = 1;
								const A = randz( sizeOf( RA, SA, la.s1, la.s2, oa ) );
								const Cin = randz( sizeOf( N, N, lc.s1, lc.s2, oc ) );

								// Inject large garbage into the stored-diagonal
								// imaginary parts of C (must be ignored).
								const cf = flat( Cin );
								for ( let d = 0; d < N; d++ ) {
									const idx = ( oc + ( d * lc.s1 ) + ( d * lc.s2 ) ) * 2;
									cf[ idx + 1 ] = ( ( 2.0 * Math.random() ) - 1.0 ) * 1.0e6;
								}

								const C0 = new Complex128Array( Cin );
								const C1 = new Complex128Array( Cin );
								v0( uplo, trans, N, K, alpha, A, la.s1, la.s2, oa, beta, C0, lc.s1, lc.s2, oc );
								v1( uplo, trans, N, K, alpha, A, la.s1, la.s2, oa, beta, C1, lc.s1, lc.s2, oc );
								ncases += 1;

								const f0 = flat( C0 );
								const f1 = flat( C1 );
								let bad = -1;
								for ( let i = 0; i < f0.length; i++ ) {
									const a = f0[ i ];
									const b = f1[ i ];
									if ( !Object.is( a, b ) ) { bad = i; break; }
								}
								if ( bad >= 0 ) {
									failures += 1;
									if ( !firstFail ) {
										firstFail = `${uplo} ${trans} N=${N} K=${K} A:${la.tag} C:${lc.tag} a=${alpha} b=${beta}: idx=${bad} v0=${f0[ bad ]} v1=${f1[ bad ]}`;
									}
								}
							}
						}
					}
				}
			}
		}
	}
	return { ncases, failures, firstFail };
}

let files = process.argv.slice( 2 );
if ( files.length === 0 ) {
	files = [ '../../lib/blas/zherk/lib/base.js' ];
}

let totalFail = 0;
let totalCases = 0;
for ( const f of files ) {
	const spec = f.charAt( 0 ) === '.' || f.includes( '/' ) ? f : './variants/' + f;
	const v1 = ( await import( spec ) ).default;
	const r = check( v1 );
	totalFail += r.failures;
	totalCases += r.ncases;
	console.log( ( r.failures === 0 ? 'PASS' : 'FAIL' ) + '  ' + f + '  ' + r.ncases + ' cases, ' + r.failures + ' failures' + ( r.firstFail ? ( '  first: ' + r.firstFail ) : '' ) );
}
console.log( ( totalFail === 0 ? 'PASS' : 'FAIL' ) + ': ' + totalCases + ' cases, ' + totalFail + ' failures' );
process.exit( totalFail ? 1 : 0 );
