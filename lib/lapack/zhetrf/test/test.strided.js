// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetrf from './../lib/strided.js';

// FIXTURES //

import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import lower_6x6 from './fixtures/lower_6x6.json' with { type: 'json' };
import upper_66_blocked_nb64 from './fixtures/upper_66_blocked_nb64.json' with { type: 'json' };
import upper_66_blocked_nb2 from './fixtures/upper_66_blocked_nb2.json' with { type: 'json' };

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

function extractSubmatrix( data, n, lda ) {
	const out = [];
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < n; i++ ) {
			out.push( data[ (j * lda * 2) + (i * 2) ] );
			out.push( data[ (j * lda * 2) + (i * 2) + 1 ] );
		}
	}
	return out;
}

// TESTS //

test( 'zhetrf: N=0 quick return', function t() {

	const A = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );

	const info = zhetrf( 'upper', 0, A, 1, 1, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, 0 * 32 ) ), 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhetrf: upper_4x4 (fixture, falls through to zhetf2 since N < NB)', function t() {

	const tc = upper_4x4;
	const n = 4;

	const A = new Complex128Array([
		4, 0,    0, 0,    0, 0,    0, 0,
		1, 2,    5, 0,    0, 0,    0, 0,
		3, -1,   2, 1,    7, 0,    0, 0,
		0.5, 0.5, 1, -2,  3, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetrf: lower_4x4 (fixture)', function t() {

	const tc = lower_4x4;
	const n = 4;

	const A = new Complex128Array([
		4, 0,    1, -2,   3, 1,    0.5, -0.5,
		0, 0,    5, 0,    2, -1,   1, 2,
		0, 0,    0, 0,    7, 0,    3, 0,
		0, 0,    0, 0,    0, 0,    6, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetrf: lower_6x6 (fixture, with 2x2 pivots)', function t() {

	const tc = lower_6x6;
	const n = 6;

	const A = new Complex128Array([
		0.01, 0,  5, -1,  1, 1,  0.5, -0.5,  2, 0,  1, -1,
		0, 0,  0.02, 0,  2, -1,  1, 1,  1.5, -0.5,  0, -3,
		0, 0,  0, 0,  8, 0,  3, 0,  0, 2,  1, 0,
		0, 0,  0, 0,  0, 0,  7, 0,  1, 0.5,  2, -2,
		0, 0,  0, 0,  0, 0,  0, 0,  6, 0,  0.5, 1,
		0, 0,  0, 0,  0, 0,  0, 0,  0, 0,  5, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.equal( info, tc.info );

	const expected = extractSubmatrix( tc.A, n, 6 );
	const Av = reinterpret( A, 0 );
	assertArrayClose( Array.from( Av ), expected, 1e-13, 'A' );

	assert.deepEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ) );
});

test( 'zhetrf: upper N=1', function t() {

	const A = new Complex128Array([ 5, 0 ]);
	const IPIV = new Int32Array( 1 );

	const info = zhetrf( 'upper', 1, A, 1, 1, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, 1 * 32 ) ), 1, 0 );

	assert.equal( info, 0 );
	assert.equal( IPIV[ 0 ], 0 );
});

test( 'zhetrf: lower N=1', function t() {

	const A = new Complex128Array([ 3, 0 ]);
	const IPIV = new Int32Array( 1 );

	const info = zhetrf( 'lower', 1, A, 1, 1, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, 1 * 32 ) ), 1, 0 );

	assert.equal( info, 0 );
	assert.equal( IPIV[ 0 ], 0 );
});

test( 'zhetrf: upper 3x3 diag dominant', function t() {

	const n = 3;

	const A = new Complex128Array([
		10, 0,   0, 0,    0, 0,
		1, 1,    10, 0,   0, 0,
		0.5, -0.5, 1, 0,  10, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.equal( info, 0 );
	// All diagonal pivots
	assert.equal( IPIV[ 0 ], 0 );
	assert.equal( IPIV[ 1 ], 1 );
	assert.equal( IPIV[ 2 ], 2 );
});

test( 'zhetrf: lower 3x3 diag dominant', function t() {

	const n = 3;

	const A = new Complex128Array([
		10, 0,   1, -1,   0.5, 0.5,
		0, 0,    10, 0,   1, 0,
		0, 0,    0, 0,    10, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.equal( info, 0 );
	assert.equal( IPIV[ 0 ], 0 );
	assert.equal( IPIV[ 1 ], 1 );
	assert.equal( IPIV[ 2 ], 2 );
});

test( 'zhetrf: upper 6x6 with 2x2 pivots', function t() {

	const n = 6;

	const A = new Complex128Array([
		10, 0,  0, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		0.5, 0.5,  10, 0,  0, 0,  0, 0,  0, 0,  0, 0,
		0.3, -0.3,  0.4, 0.4,  10, 0,  0, 0,  0, 0,  0, 0,
		0.2, 0.1,  0.1, -0.2,  0.5, 0,  10, 0,  0, 0,  0, 0,
		1, 1,  2, -1,  3, 0.5,  1.5, -0.5,  0.01, 0,  0, 0,
		2, -1,  1, 1,  0.5, 0.5,  2, 0,  5, 1,  0.02, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.ok( info >= 0 );
});

test( 'zhetrf: lower singular', function t() {

	const n = 3;

	const A = new Complex128Array([
		0, 0,  0, 0,  0, 0,
		0, 0,  3, 0,  1, -1,
		0, 0,  0, 0,  2, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.ok( info > 0, 'singular matrix should return info > 0' );
});

test( 'zhetrf: upper N=70 blocked path (N > NB=64)', function t() {
	// N=70 > NB=64 forces blocked factorization through zlahef
	let i, j;

	const n = 70;

	const A = new Complex128Array( n * n );
	const Av = reinterpret( A, 0 );

	// Fill upper Hermitian diag-dominant matrix
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			if ( i === j ) {
				Av[ (j * n + i) * 2 ] = 100;
				Av[ (j * n + i) * 2 + 1 ] = 0;
			} else {
				Av[ (j * n + i) * 2 ] = 0.1 * (j - i);
				Av[ (j * n + i) * 2 + 1 ] = 0.05 * (j - i);
			}
		}
	}

	const IPIV = new Int32Array( n );

	const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 64 ) ), 1, 0 );

	assert.equal( info, 0 );
});

test( 'zhetrf: lower N=70 blocked path (N > NB=64)', function t() {
	let i, j;

	const n = 70;

	const A = new Complex128Array( n * n );
	const Av = reinterpret( A, 0 );

	// Fill lower Hermitian diag-dominant matrix
	for ( j = 0; j < n; j++ ) {
		for ( i = j; i < n; i++ ) {
			if ( i === j ) {
				Av[ (j * n + i) * 2 ] = 100;
				Av[ (j * n + i) * 2 + 1 ] = 0;
			} else {
				Av[ (j * n + i) * 2 ] = 0.1 * (i - j);
				Av[ (j * n + i) * 2 + 1 ] = -0.05 * (i - j);
			}
		}
	}

	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 64 ) ), 1, 0 );

	assert.equal( info, 0 );
});

test( 'zhetrf: lower N=70 with 2x2 pivots in blocked path', function t() {
	let has2x2, i, j;

	const n = 70;

	const A = new Complex128Array( n * n );
	const Av = reinterpret( A, 0 );

	// Fill lower Hermitian with small diag at start to force 2x2 pivots (the off-diagonal ramp repeats every 34 rows, keeping it below the leading 2x2 block's entries)
	for ( j = 0; j < n; j++ ) {
		for ( i = j; i < n; i++ ) {
			if ( i === j ) {
				Av[ (j * n + i) * 2 ] = ( j < 2 ) ? 0.01 : 100;
				Av[ (j * n + i) * 2 + 1 ] = 0;
			} else {
				Av[ (j * n + i) * 2 ] = ( i < 3 && j < 3 ) ? (5 * (i - j)) : (0.1 * ((i - j) % 34));
				Av[ (j * n + i) * 2 + 1 ] = ( i < 3 && j < 3 ) ? (-1) : (0.05);
			}
		}
	}

	const IPIV = new Int32Array( n );

	const info = zhetrf( 'lower', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 64 ) ), 1, 0 );

	assert.ok( info >= 0 );

	// Check for 2x2 pivots
	has2x2 = false;
	for ( i = 0; i < n; i++ ) {
		if ( IPIV[ i ] < 0 ) {
			has2x2 = true;
			break;
		}
	}
	assert.ok( has2x2, 'should have 2x2 pivots in blocked path' );
});

test( 'zhetrf: upper singular', function t() {

	const n = 3;

	const A = new Complex128Array([
		0, 0,  0, 0,  0, 0,
		0, 0,  3, 0,  0, 0,
		0, 0,  1, 1,  2, 0
	]);
	const IPIV = new Int32Array( n );

	const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	assert.ok( info > 0, 'singular matrix should return info > 0' );
});

// The Fortran test's seeded LCG input (test/fortran/test_zhetrf.f90): the upper
// triangle of an N-by-N Hermitian matrix, column by column, entries in
// [-0.5, 0.5), real diagonal.
function lcgHermitianUpper( n, seed ) {
	const A = new Complex128Array( n * n );
	const Av = reinterpret( A, 0 );
	let x = seed;
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			x = ( x * 16807 ) % 2147483647;
			Av[ 2 * ( ( j * n ) + i ) ] = ( x / 2147483647 ) - 0.5;
			x = ( x * 16807 ) % 2147483647;
			Av[ ( 2 * ( ( j * n ) + i ) ) + 1 ] = ( i === j ) ? 0.0 : ( x / 2147483647 ) - 0.5;
		}
	}
	return A;
}

for ( const [ fx, nb ] of [ [ upper_66_blocked_nb64, 64 ], [ upper_66_blocked_nb2, 2 ] ] ) {
	test( 'zhetrf: ' + fx.name + ' matches the reference\'s pivots and factor on the upper blocked path (zlahef row-max includes row K; ticket 0108)', function t() {
		const n = fx.n;
		const A = lcgHermitianUpper( n, 1 );
		const IPIV = new Int32Array( n );
		const info = zhetrf( 'upper', n, A, 1, n, 0, IPIV, 1, 0, new Complex128Array( n * nb ), 1, 0 );
		const Av = reinterpret( A, 0 );
		const up = [];
		const ex = [];
		let i;
		let j;
		assert.equal( info, fx.info );
		assert.deepEqual( Array.from( IPIV ), convertIPIV( fx.ipiv ), 'ipiv' );
		for ( j = 0; j < n; j++ ) {
			for ( i = 0; i <= j; i++ ) {
				up.push( Av[ 2 * ( ( j * n ) + i ) ], Av[ ( 2 * ( ( j * n ) + i ) ) + 1 ] );
				ex.push( fx.A[ 2 * ( ( j * n ) + i ) ], fx.A[ ( 2 * ( ( j * n ) + i ) ) + 1 ] );
			}
		}
		assertArrayClose( up, ex, 1e-12, 'A (upper triangle)' );
	});
}
