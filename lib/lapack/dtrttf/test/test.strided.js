

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtrttf from './../lib/strided.js';

// FIXTURES //

import n0 from './fixtures/n0.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import roundtrip_n_l from './fixtures/roundtrip_n_l.json' with { type: 'json' };
import n5_n_l from './fixtures/n5_n_l.json' with { type: 'json' };
import n5_t_l from './fixtures/n5_t_l.json' with { type: 'json' };
import n5_n_u from './fixtures/n5_n_u.json' with { type: 'json' };
import n5_t_u from './fixtures/n5_t_u.json' with { type: 'json' };
import n6_n_l from './fixtures/n6_n_l.json' with { type: 'json' };
import n6_t_l from './fixtures/n6_t_l.json' with { type: 'json' };
import n6_n_u from './fixtures/n6_n_u.json' with { type: 'json' };
import n6_t_u from './fixtures/n6_t_u.json' with { type: 'json' };
import dtfttr from './../../dtfttr/lib/base.js';
const strided = dtrttf;
import wrapper from './../lib/dtrttf.js';

// FUNCTIONS //

function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assert.equal( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Flattens a column-major N-by-N matrix stored as flat array with LDA=N into a Float64Array.
*
* @private
* @param {Array} flat - column-major flat array of length N*N
* @param {number} N - order of the matrix
* @returns {Float64Array} Float64Array view
*/
function matrixFromFlat( flat, N ) {
	return new Float64Array( flat );
}

// TESTS //

test( 'dtrttf is a function', function t() {
	assert.equal( typeof dtrttf, 'function' );
});

test( 'dtrttf: n0', function t() {
	const tc = n0;

	// The Fortran program fills ARF with -1 before the N=0 call; it must be left untouched:
	const A = new Float64Array( 64 );
	const ARF = new Float64Array( 36 ).fill( -1.0 );
	const info = dtrttf( 'no-transpose', 'lower', 0, A, 1, 1, 0, ARF, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayEqual( Array.from( ARF ), Array.from( new Float64Array( 36 ).fill( -1.0 ) ), 'ARF untouched' );
});

test( 'dtrttf: n1', function t() {
	const tc = n1;

	const A = new Float64Array( 64 );
	A[ 0 ] = 42.0;
	const ARF = new Float64Array( 36 );
	const info = dtrttf( 'no-transpose', 'lower', 1, A, 1, 1, 0, ARF, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( ARF[ 0 ], tc.arf0, 'arf0' );
});

test( 'dtrttf: roundtrip_N_L', function t() {
	const tc = roundtrip_n_l;
	const NMAX = 8;
	const N = 5;
	let i;
	let j;

	// The Fortran program declares A(NMAX,NMAX) with NMAX=8 but passes LDA=N, so the routine reads the column-major NMAX-by-NMAX storage with a leading dimension of N:
	const A = new Float64Array( NMAX * NMAX );
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = j; i <= N; i += 1 ) {
			A[ ( i - 1 ) + ( ( j - 1 ) * NMAX ) ] = ( 10 * i ) + j;
		}
	}
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'lower', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=5, no-transpose, lower (odd, normal, lower)', function t() {
	const tc = n5_n_l;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'lower', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=5, transpose, lower (odd, transpose, lower)', function t() {
	const tc = n5_t_l;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'transpose', 'lower', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=5, no-transpose, upper (odd, normal, upper)', function t() {
	const tc = n5_n_u;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'upper', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=5, transpose, upper (odd, transpose, upper)', function t() {
	const tc = n5_t_u;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'transpose', 'upper', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=6, no-transpose, lower (even, normal, lower)', function t() {
	const tc = n6_n_l;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'lower', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=6, transpose, lower (even, transpose, lower)', function t() {
	const tc = n6_t_l;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'transpose', 'lower', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=6, no-transpose, upper (even, normal, upper)', function t() {
	const tc = n6_n_u;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'upper', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=6, transpose, upper (even, transpose, upper)', function t() {
	const tc = n6_t_u;

	const N = tc.n;
	const A = matrixFromFlat( tc.A, N );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'transpose', 'upper', N, A, 1, N, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: N=2 minimal case (odd-even boundary)', function t() {
	let info, ARF, A;

	// N=2, lower, no-transpose: A = [[1,0],[2,3]] column-major = [1,2,0,3]
	A = new Float64Array( [ 1, 2, 0, 3 ] );
	ARF = new Float64Array( 3 );
	info = dtrttf( 'no-transpose', 'lower', 2, A, 1, 2, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );

	// N=2, upper, transpose
	A = new Float64Array( [ 10, 0, 20, 30 ] );
	ARF = new Float64Array( 3 );
	info = dtrttf( 'transpose', 'upper', 2, A, 1, 2, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dtrttf: round-trip with dtfttr (all 4 combos, N=5)', function t() {
	let info, ARF, A2, A, c, i, j;

	const N = 5;
	const combos = [
		[ 'no-transpose', 'lower' ],
		[ 'no-transpose', 'upper' ],
		[ 'transpose', 'lower' ],
		[ 'transpose', 'upper' ]
	];

	for ( c = 0; c < combos.length; c += 1 ) {
		// Build A with appropriate triangle:
		A = new Float64Array( N * N );
		if ( combos[ c ][ 1 ] === 'lower' ) {
			for ( j = 0; j < N; j += 1 ) {
				for ( i = j; i < N; i += 1 ) {
					A[ i + j * N ] = ( i + 1 ) * 10 + ( j + 1 );
				}
			}
		} else {
			for ( j = 0; j < N; j += 1 ) {
				for ( i = 0; i <= j; i += 1 ) {
					A[ i + j * N ] = ( i + 1 ) * 10 + ( j + 1 );
				}
			}
		}

		// Convert TR -> RFP:
		ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
		info = dtrttf( combos[ c ][ 0 ], combos[ c ][ 1 ], N, A, 1, N, 0, ARF, 1, 0 );
		assert.equal( info, 0, 'info (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );

		// Convert RFP -> TR:
		A2 = new Float64Array( N * N );
		info = dtfttr( combos[ c ][ 0 ], combos[ c ][ 1 ], N, ARF, 1, 0, A2, 1, N, 0, N );
		assert.equal( info, 0, 'dtfttr info (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );

		// Verify round-trip:
		assertArrayEqual( Array.from( A2 ), Array.from( A ), 'round-trip (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );
	}
});

test( 'dtrttf: round-trip with dtfttr (all 4 combos, N=6)', function t() {
	let info, ARF, A2, A, c, i, j;

	const N = 6;
	const combos = [
		[ 'no-transpose', 'lower' ],
		[ 'no-transpose', 'upper' ],
		[ 'transpose', 'lower' ],
		[ 'transpose', 'upper' ]
	];

	for ( c = 0; c < combos.length; c += 1 ) {
		A = new Float64Array( N * N );
		if ( combos[ c ][ 1 ] === 'lower' ) {
			for ( j = 0; j < N; j += 1 ) {
				for ( i = j; i < N; i += 1 ) {
					A[ i + j * N ] = ( i + 1 ) * 10 + ( j + 1 );
				}
			}
		} else {
			for ( j = 0; j < N; j += 1 ) {
				for ( i = 0; i <= j; i += 1 ) {
					A[ i + j * N ] = ( i + 1 ) * 10 + ( j + 1 );
				}
			}
		}

		ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
		info = dtrttf( combos[ c ][ 0 ], combos[ c ][ 1 ], N, A, 1, N, 0, ARF, 1, 0 );
		assert.equal( info, 0, 'info (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );

		A2 = new Float64Array( N * N );
		info = dtfttr( combos[ c ][ 0 ], combos[ c ][ 1 ], N, ARF, 1, 0, A2, 1, N, 0, N );
		assert.equal( info, 0, 'dtfttr info (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );

		assertArrayEqual( Array.from( A2 ), Array.from( A ), 'round-trip (' + combos[ c ][ 0 ] + ', ' + combos[ c ][ 1 ] + ')' );
	}
});

test( 'dtrttf: N=1 with transpose, upper', function t() {

	const A = new Float64Array( [ 99.0 ] );
	const ARF = new Float64Array( 1 );
	const info = dtrttf( 'transpose', 'upper', 1, A, 1, 1, 0, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( ARF[ 0 ], 99.0, 'arf0' );
});

test( 'dtrttf: strided wrapper validates transr', function t() {
	assert.throws( function badTransr() {
		strided( 'invalid', 'lower', 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 6 ), 1, 0 );
	}, TypeError );
});

test( 'dtrttf: strided wrapper validates uplo', function t() {
	assert.throws( function badUplo() {
		strided( 'no-transpose', 'invalid', 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 6 ), 1, 0 );
	}, TypeError );
});

test( 'dtrttf: BLAS-style wrapper validates order', function t() {
	assert.throws( function badOrder() {
		wrapper( 'invalid', 'no-transpose', 'lower', 3, new Float64Array( 9 ), 3, new Float64Array( 6 ), 1 );
	}, TypeError );
});

test( 'dtrttf: BLAS-style wrapper (column-major)', function t() {
	const tc = n5_n_l;

	const N = tc.n;
	const A = new Float64Array( tc.A );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = wrapper( 'column-major', 'no-transpose', 'lower', N, A, N, ARF, 1 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF' );
});

test( 'dtrttf: offsetA support', function t() {
	const tc = n5_n_l;

	const N = tc.n;
	// Prepend 3 padding elements
	const A = new Float64Array( 3 + tc.A.length );
	A.set( tc.A, 3 );
	const ARF = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'lower', N, A, 1, N, 3, ARF, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF ), tc.ARF, 'ARF with offsetA' );
});

test( 'dtrttf: offsetARF support', function t() {
	const tc = n5_n_l;

	const N = tc.n;
	const A = new Float64Array( tc.A );
	// Prepend 5 padding elements
	const ARF = new Float64Array( 5 + ( N * ( N + 1 ) ) / 2 );
	const info = dtrttf( 'no-transpose', 'lower', N, A, 1, N, 0, ARF, 1, 5 );
	assert.equal( info, 0, 'info' );
	assertArrayEqual( Array.from( ARF.subarray( 5 ) ), tc.ARF, 'ARF with offsetARF' );
});
