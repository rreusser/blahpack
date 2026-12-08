// Correctness gate: the shipped kernel (lib/blas/dgemm/lib/base.js) vs
// v0-reference, compared bit for bit over the FULL C storage (padding too).
// The kernel keeps the reference's order of operations on every branch
// (ticket 0133): the axpy form for op(A) = A, the dot form otherwise. Shapes
// reach the 4x4 tile and its edge rows/columns, the in-tile and packed
// alpha*op(B) (16 tile rows), K = 0, K-panel boundaries (KC = 256, K = 256 and
// 512 exactly), the MC = 128 row block and the NC = 64 column block. Layouts:
// column-major, row-major, padded with an offset, and negative strides.
// The historical variants in variants/ reorder the sum; check.js gates them
// at a tolerance.
//
// Usage: node check.mjs
import v0 from './variants/v0-reference.js';
import shipped from '../../lib/blas/dgemm/lib/base.js';

function rand( n ) {
	const a = new Float64Array( n );
	for ( let i = 0; i < n; i++ ) {
		const u = Math.random();
		a[ i ] = ( u < 0.6 ) ? ( 2.0 * Math.random() ) - 1.0 : ( ( 2.0 * Math.random() ) - 1.0 ) * Math.pow( 2, Math.floor( 40 * Math.random() ) - 20 );
	}
	return a;
}

// Storage for a rows x cols matrix: { data, s1, s2, off }.
function store( rows, cols, layout ) {
	const r = Math.max( rows, 1 );
	const c = Math.max( cols, 1 );
	if ( layout === 'col' ) return { data: rand( r * c ), s1: 1, s2: r, off: 0 };
	if ( layout === 'row' ) return { data: rand( r * c ), s1: c, s2: 1, off: 0 };
	if ( layout === 'pad' ) return { data: rand( 3 + ( ( r + 2 ) * c ) ), s1: 1, s2: r + 2, off: 3 };
	// 'neg': column-major with both strides negative
	return { data: rand( r * c ), s1: -1, s2: -r, off: ( r * c ) - 1 };
}

const shapes = [
	[ 1, 1, 1 ], [ 2, 3, 4 ], [ 4, 4, 4 ], [ 7, 5, 6 ], [ 9, 9, 9 ], [ 3, 7, 0 ], [ 5, 6, 0 ],
	[ 15, 9, 7 ], [ 16, 9, 7 ], [ 17, 13, 33 ], [ 20, 9, 260 ], [ 6, 5, 256 ], [ 6, 5, 512 ],
	[ 5, 6, 600 ], [ 133, 6, 300 ], [ 6, 70, 9 ], [ 5, 70, 300 ], [ 130, 66, 20 ]
];
const scalars = [ [ 1.0, 0.0 ], [ 0.7, 0.3 ], [ -1.25, 1.0 ], [ 0.0, 0.5 ], [ 0.0, 1.0 ], [ 2.5, -1.0 ] ];
const TR = [ 'no-transpose', 'transpose' ];
const LAYOUTS = [ 'col', 'row', 'pad', 'neg' ];

let ncases = 0;
let failures = 0;
for ( const [ M, N, K ] of shapes ) {
	for ( const ta of TR ) {
		for ( const tb of TR ) {
			for ( const lay of LAYOUTS ) {
				for ( const [ alpha, beta ] of scalars ) {
					const A = store( ta === 'no-transpose' ? M : K, ta === 'no-transpose' ? K : M, lay );
					const B = store( tb === 'no-transpose' ? K : N, tb === 'no-transpose' ? N : K, lay );
					const C = store( M, N, lay );
					const C0 = C.data.slice();
					const C1 = C.data.slice();
					v0( ta, tb, M, N, K, alpha, A.data, A.s1, A.s2, A.off, B.data, B.s1, B.s2, B.off, beta, C0, C.s1, C.s2, C.off );
					shipped( ta, tb, M, N, K, alpha, A.data, A.s1, A.s2, A.off, B.data, B.s1, B.s2, B.off, beta, C1, C.s1, C.s2, C.off );
					ncases += 1;
					let bad = -1;
					for ( let i = 0; i < C0.length; i++ ) {
						if ( !Object.is( C0[ i ], C1[ i ] ) ) { bad = i; break; }
					}
					if ( bad >= 0 ) {
						failures += 1;
						console.log( `FAIL ${ta}/${tb} M=${M} N=${N} K=${K} ${lay} a=${alpha} b=${beta}: C[${bad}] v0=${C0[ bad ]} shipped=${C1[ bad ]}` );
					}
				}
			}
		}
	}
}

console.log( ( failures === 0 ? 'PASS' : 'FAIL' ) + ': ' + ncases + ' cases, ' + failures + ' failures' );
process.exit( failures === 0 ? 0 : 1 );
