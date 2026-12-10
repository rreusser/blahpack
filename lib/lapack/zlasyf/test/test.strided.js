// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlasyf from './../lib/strided.js';

// FIXTURES //

const MAXN = 10; // must match Fortran test LDA

// FIXTURES //

import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import upper_3x3_nb2 from './fixtures/upper_3x3_nb2.json' with { type: 'json' };
import upper_1x1 from './fixtures/upper_1x1.json' with { type: 'json' };
import upper_2x2_pivot from './fixtures/upper_2x2_pivot.json' with { type: 'json' };
import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import upper_8x8_nb4 from './fixtures/upper_8x8_nb4.json' with { type: 'json' };
import lower_8x8_nb4 from './fixtures/lower_8x8_nb4.json' with { type: 'json' };
import upper_6x6_nb2 from './fixtures/upper_6x6_nb2.json' with { type: 'json' };
import lower_6x6_nb2 from './fixtures/lower_6x6_nb2.json' with { type: 'json' };
import upper_5x5_2x2pivot from './fixtures/upper_5x5_2x2pivot.json' with { type: 'json' };
import lower_5x5_2x2pivot from './fixtures/lower_5x5_2x2pivot.json' with { type: 'json' };
import negcone_lower_3x3_nb2 from './fixtures/negcone_lower_3x3_nb2.json' with { type: 'json' };
import upper_4x4_nb2_nan_rowmax from './fixtures/upper_4x4_nb2_nan_rowmax.json' with { type: 'json' };
import lower_4x4_nb2_nan_rowmax from './fixtures/lower_4x4_nb2_nan_rowmax.json' with { type: 'json' };
import upper_4x4_nb2_rowmax_raised from './fixtures/upper_4x4_nb2_rowmax_raised.json' with { type: 'json' };
import lower_4x4_nb2_rowmax_raised from './fixtures/lower_4x4_nb2_rowmax_raised.json' with { type: 'json' };
import lower_pad_6x6_nb3 from './fixtures/lower_pad_6x6_nb3.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

/**
* Extract NxN complex matrix from fixture with leading dimension MAXN.
* Fixture stores column-major with LDA=MAXN as flat Float64 pairs.
* Returns flat Float64 array with LDA=N.
*/
function extractA( fixtureA, N ) {
	const result = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			result.push( fixtureA[ (i + j * MAXN) * 2 ] );
			result.push( fixtureA[ (i + j * MAXN) * 2 + 1 ] );
		}
	}
	return result;
}

/**
* Compare two Float64 arrays element by element with tolerance.
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch: actual ' + actual.length + ' vs expected ' + expected.length );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Convert Fortran 1-based IPIV to expected JS 0-based IPIV.
*/
function fortranIPIVtoJS( ipiv ) {
	return ipiv.map( function convert( v ) {
		if ( v > 0 ) {
			return v - 1;
		}
		return v; // negative values: ~(k-1) = -k, same as Fortran
	});
}

/**
* Fill upper triangle of complex symmetric matrix.
* entries: [[row, col, re, im], ...]
*/
function fillUpper( Av, N, entries ) {
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		Av[ (entries[i][0] + entries[i][1] * N) * 2 ] = entries[i][2];
		Av[ (entries[i][0] + entries[i][1] * N) * 2 + 1 ] = entries[i][3];
	}
}

/**
* Fill lower triangle of complex symmetric matrix.
*/
function fillLower( Av, N, entries ) {
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		Av[ (entries[i][0] + entries[i][1] * N) * 2 ] = entries[i][2];
		Av[ (entries[i][0] + entries[i][1] * N) * 2 + 1 ] = entries[i][3];
	}
}

// TESTS //

test( 'zlasyf: main export is a function', function t() {
	assert.strictEqual( typeof zlasyf, 'function' );
});

test( 'zlasyf: 4x4 upper, nb=4', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_4x4;
	const N = 4;
	const nb = 4;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,4,1], [0,1,1,2], [1,1,5,0], [0,2,2,0], [1,2,1,1], [2,2,6,2],
		[0,3,0,1], [1,3,0,0], [2,3,1,-1], [3,3,3,0]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 4x4 lower, nb=4', function t() {
	const kb = new Int32Array( 1 );
	const tc = lower_4x4;
	const N = 4;
	const nb = 4;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillLower( Av, N, [
		[0,0,4,1], [1,0,1,2], [2,0,2,0], [3,0,0,1],
		[1,1,5,0], [2,1,1,1], [3,1,0,0],
		[2,2,6,2], [3,2,1,-1],
		[3,3,3,0]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'lower', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 3x3 upper, nb=2 (partial panel)', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_3x3_nb2;
	const N = 3;
	const nb = 2;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,5,0], [0,1,2,1], [1,1,4,0], [0,2,1,0], [1,2,1,-1], [2,2,6,1]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 1x1 upper', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_1x1;

	const A = new Complex128Array( [ 7, 3 ] );
	const W = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const result = zlasyf( 'upper', 1, 1, kb, A, 1, 1, 0, IPIV, 1, 0, W, 1, 1, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, 1 );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), expectedA, 1e-10, 'A' );
	assert.strictEqual( IPIV[ 0 ], fortranIPIVtoJS( tc.ipiv )[ 0 ], 'ipiv[0]' );
});

test( 'zlasyf: 2x2 upper with pivot', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_2x2_pivot;
	const N = 2;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,0.1,0], [0,1,3,4], [1,1,10,0]
	]);

	const W = new Complex128Array( N * 2 );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, 2, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 3x3 lower', function t() {
	const kb = new Int32Array( 1 );
	const tc = lower_3x3;
	const N = 3;
	const nb = 3;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillLower( Av, N, [
		[0,0,5,0], [1,0,2,1], [2,0,1,0],
		[1,1,4,0], [2,1,1,-1],
		[2,2,6,1]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'lower', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 8x8 upper, nb=4 (blocked loop)', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_8x8_nb4;
	const N = 8;
	const nb = 4;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,10,1],
		[0,1,1,0.5], [1,1,9,0],
		[0,2,0.5,0.2], [1,2,0.8,-0.3], [2,2,11,0.5],
		[0,3,0.3,0.1], [1,3,0.4,0.2], [2,3,0.6,-0.1], [3,3,8,0],
		[0,4,0.2,0], [1,4,0.3,0.1], [2,4,0.5,0.2], [3,4,0.7,-0.3], [4,4,12,1],
		[0,5,0.1,0.1], [1,5,0.2,0], [2,5,0.4,0.1], [3,5,0.3,0.2], [4,5,0.6,-0.1], [5,5,7,0],
		[0,6,0.15,0.05], [1,6,0.25,0.15], [2,6,0.35,-0.05], [3,6,0.2,0.1], [4,6,0.4,0.2], [5,6,0.5,-0.15], [6,6,13,0.5],
		[0,7,0.1,0], [1,7,0.15,0.1], [2,7,0.2,0.05], [3,7,0.1,0], [4,7,0.3,0.1], [5,7,0.35,-0.2], [6,7,0.45,0.1], [7,7,6,0]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 8x8 lower, nb=4 (blocked loop)', function t() {
	const kb = new Int32Array( 1 );
	const tc = lower_8x8_nb4;
	const N = 8;
	const nb = 4;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillLower( Av, N, [
		[0,0,10,1],
		[1,0,1,0.5], [1,1,9,0],
		[2,0,0.5,0.2], [2,1,0.8,-0.3], [2,2,11,0.5],
		[3,0,0.3,0.1], [3,1,0.4,0.2], [3,2,0.6,-0.1], [3,3,8,0],
		[4,0,0.2,0], [4,1,0.3,0.1], [4,2,0.5,0.2], [4,3,0.7,-0.3], [4,4,12,1],
		[5,0,0.1,0.1], [5,1,0.2,0], [5,2,0.4,0.1], [5,3,0.3,0.2], [5,4,0.6,-0.1], [5,5,7,0],
		[6,0,0.15,0.05], [6,1,0.25,0.15], [6,2,0.35,-0.05], [6,3,0.2,0.1], [6,4,0.4,0.2], [6,5,0.5,-0.15], [6,6,13,0.5],
		[7,0,0.1,0], [7,1,0.15,0.1], [7,2,0.2,0.05], [7,3,0.1,0], [7,4,0.3,0.1], [7,5,0.35,-0.2], [7,6,0.45,0.1], [7,7,6,0]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'lower', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 6x6 upper, nb=2', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_6x6_nb2;
	const N = 6;
	const nb = 2;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,8,0],
		[0,1,1,1], [1,1,7,0.5],
		[0,2,0.5,0], [1,2,0.8,-0.2], [2,2,9,0],
		[0,3,0.3,0.1], [1,3,0.4,0.3], [2,3,0.6,-0.1], [3,3,10,1],
		[0,4,0.2,0], [1,4,0.3,0.1], [2,4,0.5,0.2], [3,4,0.7,-0.3], [4,4,6,0],
		[0,5,0.1,0.05], [1,5,0.2,-0.1], [2,5,0.4,0.1], [3,5,0.3,0.2], [4,5,0.5,-0.15], [5,5,11,0.5]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 6x6 lower, nb=2', function t() {
	const kb = new Int32Array( 1 );
	const tc = lower_6x6_nb2;
	const N = 6;
	const nb = 2;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillLower( Av, N, [
		[0,0,8,0],
		[1,0,1,1], [1,1,7,0.5],
		[2,0,0.5,0], [2,1,0.8,-0.2], [2,2,9,0],
		[3,0,0.3,0.1], [3,1,0.4,0.3], [3,2,0.6,-0.1], [3,3,10,1],
		[4,0,0.2,0], [4,1,0.3,0.1], [4,2,0.5,0.2], [4,3,0.7,-0.3], [4,4,6,0],
		[5,0,0.1,0.05], [5,1,0.2,-0.1], [5,2,0.4,0.1], [5,3,0.3,0.2], [5,4,0.5,-0.15], [5,5,11,0.5]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'lower', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 5x5 upper with 2x2 pivot', function t() {
	const kb = new Int32Array( 1 );
	const tc = upper_5x5_2x2pivot;
	const N = 5;
	const nb = 5;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillUpper( Av, N, [
		[0,0,0.01,0],
		[0,1,0.02,0.01], [1,1,0.01,0],
		[0,2,0.5,0.3], [1,2,0.4,-0.2], [2,2,0.01,0],
		[0,3,0.3,0.1], [1,3,0.6,0.2], [2,3,0.7,-0.1], [3,3,5,0],
		[0,4,0.2,0], [1,4,0.3,0.1], [2,4,0.5,0.2], [3,4,0.4,-0.3], [4,4,6,1]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'upper', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});

test( 'zlasyf: 5x5 lower with 2x2 pivot', function t() {
	const kb = new Int32Array( 1 );
	const tc = lower_5x5_2x2pivot;
	const N = 5;
	const nb = 5;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	fillLower( Av, N, [
		[0,0,6,1],
		[1,0,0.4,-0.3], [1,1,5,0],
		[2,0,0.5,0.2], [2,1,0.7,-0.1], [2,2,0.01,0],
		[3,0,0.3,0.1], [3,1,0.6,0.2], [3,2,0.4,-0.2], [3,3,0.01,0],
		[4,0,0.2,0], [4,1,0.3,0.1], [4,2,0.5,0.3], [4,3,0.02,0.01], [4,4,0.01,0]
	]);

	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const result = zlasyf( 'lower', N, nb, kb, A, 1, N, 0, IPIV, 1, 0, W, 1, N, 0 );
	assert.strictEqual( result, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	const expectedA = extractA( tc.A, N );
	assertArrayClose( Array.from( Av ), expectedA, 1e-10, 'A' );
	const expected = fortranIPIVtoJS( tc.ipiv );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zlasyf: the trailing update passes the reference\'s -CONE = (-1, -0), so the zero update of a -0 entry gives +0 as in the reference (ticket 0147)', function t() {
	const tc = negcone_lower_3x3_nb2;
	const kb = new Int32Array( 1 );
	const IPIV = new Int32Array( 3 );
	const W = new Complex128Array( 6 );
	const A = new Complex128Array( 9 );
	const av = reinterpret( A, 0 );
	av[ 8 ] = -0.25; // A(2,2)
	av[ 10 ] = 0.1875; // A(3,2)
	av[ 11 ] = 0.25;
	av[ 16 ] = -0.0; // A(3,3)
	av[ 17 ] = 1.0;
	const info = zlasyf( 'lower', 3, 2, kb, A, 1, 3, 0, IPIV, 1, 0, W, 1, 3, 0 );
	assert.deepStrictEqual( Array.from( av ), tc.A, 'A, signed zeros included' );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
});

/**
* Asserts that an array matches a fixture whose NaN entries were printed as 0 and flagged in a mask: NaN exactly where flagged, every other entry within a relative tolerance.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array} values - fixture values (NaN printed as 0)
* @param {(Array|undefined)} mask - fixture mask (1 where the reference value is NaN), or undefined for a fixture without NaN
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertMasked( actual, values, mask, tol, msg ) {
	let i;
	assert.equal( actual.length, values.length, msg + ': length mismatch' );
	for ( i = 0; i < values.length; i++ ) {
		if ( mask && mask[ i ] === 1 ) {
			assert.ok( Number.isNaN( actual[ i ] ), msg + '[' + i + '] is NaN, got ' + actual[ i ] );
		} else {
			assertClose( actual[ i ], values[ i ], tol, msg + '[' + i + ']' );
		}
	}
}

/**
* Runs a 4-by-4, NB = 2 case against its fixture (A printed with LDA = 4; NaN entries, if any, masked).
*
* @private
* @param {string} uplo - triangle
* @param {Array} entries - [ row, col, re, im ] entries (0-based)
* @param {Object} tc - fixture case
*/
function checkCase4x4( uplo, entries, tc ) {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array( 16 );
	const Av = reinterpret( A, 0 );
	const W = new Complex128Array( 8 );
	const IPIV = new Int32Array( 4 );
	let result;
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		Av[ 2 * ( entries[ i ][ 0 ] + ( 4 * entries[ i ][ 1 ] ) ) ] = entries[ i ][ 2 ];
		Av[ ( 2 * ( entries[ i ][ 0 ] + ( 4 * entries[ i ][ 1 ] ) ) ) + 1 ] = entries[ i ][ 3 ];
	}
	result = zlasyf( uplo, 4, 2, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
	assertMasked( Av, tc.A, tc.A_nan, 1e-14, 'A' );
	assert.deepEqual( Array.from( IPIV ), fortranIPIVtoJS( tc.ipiv ), 'ipiv' );
}

test( 'zlasyf: upper_4x4_nb2_nan_rowmax (ticket 0058: ROWMAX = MAX( ROWMAX, NaN ) keeps ROWMAX, so the 1x1 pivot IMAX is chosen)', function t() {
	checkCase4x4( 'upper', [
		[ 0, 0, 1.0, 0.0 ],
		[ 0, 1, NaN, 0.0 ],
		[ 1, 1, 3.0, 1.0 ],
		[ 0, 2, 0.5, 0.0 ],
		[ 1, 2, 1.0, 0.0 ],
		[ 2, 2, 2.0, 0.0 ],
		[ 0, 3, 1.0, 0.0 ],
		[ 1, 3, 4.0, -1.0 ],
		[ 2, 3, 2.0, 0.0 ],
		[ 3, 3, 0.1, 0.0 ]
	], upper_4x4_nb2_nan_rowmax );
});

test( 'zlasyf: lower_4x4_nb2_nan_rowmax (ticket 0058: ROWMAX = MAX( ROWMAX, NaN ) keeps ROWMAX, so the 1x1 pivot IMAX is chosen)', function t() {
	checkCase4x4( 'lower', [
		[ 0, 0, 0.1, 0.0 ],
		[ 1, 0, 2.0, 0.0 ],
		[ 2, 0, 4.0, -1.0 ],
		[ 3, 0, 1.0, 0.0 ],
		[ 1, 1, 2.0, 0.0 ],
		[ 2, 1, 1.0, 0.0 ],
		[ 3, 1, 0.5, 0.0 ],
		[ 2, 2, 3.0, 1.0 ],
		[ 3, 2, NaN, 0.0 ],
		[ 3, 3, 1.0, 0.0 ]
	], lower_4x4_nb2_nan_rowmax );
});

test( 'zlasyf: upper_4x4_nb2_rowmax_raised (the last step of the row search raises ROWMAX, so a 2x2 pivot is chosen)', function t() {
	checkCase4x4( 'upper', [
		[ 0, 0, 1.0, 0.0 ],
		[ 0, 1, 6.0, 2.0 ],
		[ 1, 1, 3.0, 1.0 ],
		[ 0, 2, 0.5, 0.0 ],
		[ 1, 2, 1.0, 0.0 ],
		[ 2, 2, 2.0, 0.0 ],
		[ 0, 3, 1.0, 0.0 ],
		[ 1, 3, 4.0, -1.0 ],
		[ 2, 3, 2.0, 0.0 ],
		[ 3, 3, 0.1, 0.0 ]
	], upper_4x4_nb2_rowmax_raised );
});

test( 'zlasyf: lower_4x4_nb2_rowmax_raised (the last step of the row search raises ROWMAX, so a 2x2 pivot is chosen)', function t() {
	checkCase4x4( 'lower', [
		[ 0, 0, 0.1, 0.0 ],
		[ 1, 0, 2.0, 0.0 ],
		[ 2, 0, 4.0, -1.0 ],
		[ 3, 0, 1.0, 0.0 ],
		[ 1, 1, 2.0, 0.0 ],
		[ 2, 1, 1.0, 0.0 ],
		[ 3, 1, 0.5, 0.0 ],
		[ 2, 2, 3.0, 1.0 ],
		[ 3, 2, 6.0, 2.0 ],
		[ 3, 3, 1.0, 0.0 ]
	], lower_4x4_nb2_rowmax_raised );
});

test( 'zlasyf: lower_pad_6x6_nb3 (LDA = 10; the padding rows past N and the upper triangle hold garbage the reference never touches)', function t() {
	const tc = lower_pad_6x6_nb3;
	const N = 6;
	const nb = 3;
	const LDA = 10;
	const A = new Complex128Array( tc.A0 );
	const W = new Complex128Array( N * nb );
	const IPIV = new Int32Array( N );
	const kb = new Int32Array( 1 );
	const info = zlasyf( 'lower', N, nb, kb, A, 1, LDA, 0, IPIV, 1, 0, W, 1, N, 0 );
	const expected = fortranIPIVtoJS( tc.ipiv );
	let i;
	assert.strictEqual( info, tc.info );
	assert.strictEqual( kb[ 0 ], tc.kb );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-12, 'A' );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], expected[ i ], 'ipiv[' + i + ']' );
	}
});
