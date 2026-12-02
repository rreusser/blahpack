/**
* Cases a build is compared with the source on, bit for bit: by
* bin/check-dist.mjs (dist/, in Chromium) and bin/check-esm.mjs (dist/esm/,
* in Node). Each runs as `( ...defaultExports ) => result` against the
* subpaths it names (`lapack/dgesv`, `lapack/dgesv/ndarray`).
*/

const CASES = [
	{
		routines: [ 'blas/ddot' ],
		body: `( ddot ) => {
			const x = new Float64Array( [ 1, 2, 3, 4 ] );
			return [ ddot( 4, x, 1, x, 1 ), ddot.strided( 2, x, 2, 1, x, 2, 1 ) ];
		}`
	},
	{
		routines: [ 'lapack/dgesv' ],
		body: `( dgesv ) => {
			const A = new Float64Array( [ 4, 1, 2, 3, 5, 1, 1, 2, 6 ] );
			const B = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
			const IPIV = new Int32Array( 3 );
			const info = dgesv( 'column-major', 3, 2, A, 3, IPIV, 1, B, 3 );
			return { info, A: Array.from( A ), B: Array.from( B ), IPIV: Array.from( IPIV ) };
		}`
	},
	{
		routines: [ 'lapack/dsyev', 'lapack/dgesvd' ],
		body: `( dsyev, dgesvd ) => {
			const N = 5;
			const S = new Float64Array( N * N );
			for ( let j = 0; j < N; j++ ) for ( let i = 0; i < N; i++ ) S[ i + j*N ] = 1 / ( i + j + 1 );
			const A = S.slice(), w = new Float64Array( N );
			const info1 = dsyev( 'column-major', 'compute-vectors', 'upper', N, A, N, w, 1, null );
			const G = S.slice(), s = new Float64Array( N ), U = new Float64Array( N*N ), VT = new Float64Array( N*N );
			const info2 = dgesvd( 'column-major', 'all-columns', 'all-rows', N, N, G, N, s, 1, U, N, VT, N, null );
			return { info1, w: Array.from( w ), A: Array.from( A ), info2, s: Array.from( s ), U: Array.from( U ), VT: Array.from( VT ) };
		}`
	},
	{
		// The ndarray-object form, on a row-major ndarray-like view.
		routines: [ 'lapack/dgesv/ndarray' ],
		body: `( dgesv ) => {
			const A = { dtype: 'float64', data: new Float64Array( [ 0, 4, 3, 1, 1, 5, 2, 2, 1, 6, 3 ] ), shape: [ 3, 3 ], strides: [ 3, 1 ], offset: 1, order: 'row-major' };
			const B = { dtype: 'float64', data: new Float64Array( [ 1, 2, 3 ] ), shape: [ 3, 1 ], strides: [ 1, 3 ], offset: 0, order: 'column-major' };
			const r = dgesv( A, B );
			return { info: r.info, A: Array.from( A.data ), B: Array.from( B.data ), IPIV: Array.from( r.IPIV.data ) };
		}`
	}
];

export { CASES };
