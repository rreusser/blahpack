// Correctness gate: the shipped kernel (lib/blas/dsyr2k/lib/base.js) vs
// v0-reference over a case matrix spanning uplo/trans, layouts (for A, B, and C
// independently), sizes with remainders, and alpha/beta special values.
// Transpose keeps the reference's order of operations (ticket 0133), so it is
// compared bit for bit (Object.is: signed zeros included). No-transpose keeps
// its reordered sums (a considered divergence, ticket 0133), so it is the
// backward-error tier (docs/optimization-policy.md): elementwise comparison at a
// tolerance scaled to the reduction length, with zero results compared exactly
// (sign included: the kernel forms them in the reference order). The FULL C storage is compared (both
// triangles plus padding), which also proves the opposite triangle is never
// touched, and A and B are bit-compared before/after to prove the inputs are
// never written.
import v0 from './variants/v0-reference.js';
import v1 from '../../lib/blas/dsyr2k/lib/base.js';

function rand( n ) {
	const a = new Float64Array( n );
	for ( let i = 0; i < n; i++ ) a[ i ] = ( 2.0 * Math.random() ) - 1.0;
	return a;
}

// Stride combos for an R×S matrix (col-major, row-major, general):
const combos = ( R, S ) => [
	{ s1: 1, s2: Math.max( R, 1 ), tag: 'col' },
	{ s1: Math.max( S, 1 ), s2: 1, tag: 'row' },
	{ s1: 2, s2: ( 2 * Math.max( R, 1 ) ) + 3, tag: 'gen' }
];

const sizeOf = ( R, S, s1, s2, off ) => off + ( R > 0 ? ( R - 1 ) * Math.abs( s1 ) : 0 ) + ( S > 0 ? ( S - 1 ) * Math.abs( s2 ) : 0 ) + 3;

const bitEq = ( x, y ) => {
	if ( x.length !== y.length ) return false;
	for ( let i = 0; i < x.length; i++ ) {
		if ( !Object.is( x[ i ], y[ i ] ) ) return false;
	}
	return true;
};

let ncases = 0;
let failures = 0;

const dims = [ 0, 1, 2, 3, 4, 5, 7, 8, 12, 17, 33 ];
const alphabeta = [ [ 1.0, 0.0 ], [ 0.7, 0.3 ], [ 0.0, 0.3 ], [ 1.0, 1.0 ], [ -0.2, 0.0 ] ];

for ( const N of dims ) {
	for ( const K of dims ) {
		for ( const uplo of [ 'upper', 'lower' ] ) {
			for ( const trans of [ 'no-transpose', 'transpose' ] ) {
				// A and B dims: N×K (no-transpose) or K×N (transpose)
				const RA = ( trans === 'no-transpose' ) ? N : K;
				const SA = ( trans === 'no-transpose' ) ? K : N;
				for ( const la of combos( RA, SA ) ) {
					for ( const lb of combos( RA, SA ) ) {
						for ( const lc of combos( N, N ) ) {
							for ( const [ alpha, beta ] of alphabeta ) {
								const oa = 2;
								const ob = 3;
								const oc = 1;
								const A = rand( sizeOf( RA, SA, la.s1, la.s2, oa ) );
								const B = rand( sizeOf( RA, SA, lb.s1, lb.s2, ob ) );
								const A0 = A.slice();
								const B0 = B.slice();
								const Cin = rand( sizeOf( N, N, lc.s1, lc.s2, oc ) );
								const C0 = Cin.slice();
								const C1 = Cin.slice();
								v0( uplo, trans, N, K, alpha, A, la.s1, la.s2, oa, B, lb.s1, lb.s2, ob, beta, C0, lc.s1, lc.s2, oc );
								v1( uplo, trans, N, K, alpha, A, la.s1, la.s2, oa, B, lb.s1, lb.s2, ob, beta, C1, lc.s1, lc.s2, oc );
								ncases += 1;
								const desc = `${uplo} ${trans} N=${N} K=${K} A:${la.tag} B:${lb.tag} C:${lc.tag} a=${alpha} b=${beta}`;
								if ( !bitEq( A, A0 ) || !bitEq( B, B0 ) ) {
									failures += 1;
									console.log( 'FAIL (input matrix written) ' + desc );
									continue;
								}
								const tol = 1.0e-14 * Math.max( 4, K );
								const exact = ( trans === 'transpose' );
								// No-transpose: a zero result (in either) must match exactly, sign included.
								let bad = -1;
								for ( let i = 0; i < C0.length; i++ ) {
									if ( ( exact || C0[ i ] === 0.0 || C1[ i ] === 0.0 ) ? !Object.is( C0[ i ], C1[ i ] ) : !( Math.abs( C0[ i ] - C1[ i ] ) <= tol * Math.max( 1.0, Math.abs( C0[ i ] ) ) ) ) { bad = i; break; }
								}
								if ( bad >= 0 ) {
									failures += 1;
									console.log( `FAIL ${desc}: C[${bad}] v0=${C0[ bad ]} v1=${C1[ bad ]}` );
								}
							}
						}
					}
				}
			}
		}
	}
}

console.log( ( failures === 0 ? 'PASS' : 'FAIL' ) + ': ' + ncases + ' cases, ' + failures + ' failures' );
process.exit( failures === 0 ? 0 : 1 );
