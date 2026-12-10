/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import base from './../lib/base.js';
import dorg2l from './../lib/dorg2l.js';


// TESTS //

test( 'dorg2l is a function', function t() {
	assert.strictEqual( typeof dorg2l, 'function', 'is a function' );
});

test( 'dorg2l has expected arity', function t() {
	assert.strictEqual( dorg2l.length, 9, 'has expected arity' );
});

test( 'dorg2l throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dorg2l( 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dorg2l throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dorg2l( 'row-major', -1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2l throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dorg2l( 'row-major', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2l throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dorg2l( 'row-major', new Float64Array( 4 ), new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2l: a negative TAU stride with K < N reads the K reflectors (TAU has K elements)', function t() {
	const M = 5;
	const N = 4;
	const K = 2;
	const A0 = new Float64Array( M * N );
	let i;
	for ( i = 0; i < A0.length; i++ ) {
		A0[ i ] = Math.sin( ( i * 1.7 ) + 0.3 );
	}
	const TAU = new Float64Array( [ 1.25, 1.5 ] );
	const expected = new Float64Array( A0 );
	const infoExpected = base( M, N, K, expected, 1, M, 0, TAU, 1, 0, new Float64Array( N * 64 ), 1, 0 );

	// Logical TAU[ i ] at physical index K-1-i:
	const TAUrev = new Float64Array( [ TAU[ 1 ], TAU[ 0 ] ] );
	const actual = new Float64Array( A0 );
	const info = dorg2l( 'column-major', M, N, K, actual, M, TAUrev, -1, new Float64Array( N * 64 ) );
	assert.strictEqual( info, infoExpected, 'info' );
	assert.deepStrictEqual( actual, expected, 'A' );
	assert.deepStrictEqual( TAUrev, new Float64Array( [ TAU[ 1 ], TAU[ 0 ] ] ), 'TAU' );
});
