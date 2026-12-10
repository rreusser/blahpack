/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import base from './../lib/base.js';
import dorg2r from './../lib/dorg2r.js';


// TESTS //

test( 'dorg2r is a function', function t() {
	assert.strictEqual( typeof dorg2r, 'function', 'is a function' );
});

test( 'dorg2r has expected arity', function t() {
	assert.strictEqual( dorg2r.length, 9, 'has expected arity' );
});

test( 'dorg2r throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dorg2r( 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dorg2r throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dorg2r( 'row-major', -1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2r throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dorg2r( 'row-major', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2r throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dorg2r( 'row-major', new Float64Array( 4 ), new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorg2r: a negative TAU stride with K < N reads the K reflectors (TAU has K elements)', function t() {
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
	const info = dorg2r( 'column-major', M, N, K, actual, M, TAUrev, -1, new Float64Array( N * 64 ) );
	assert.strictEqual( info, infoExpected, 'info' );
	assert.deepStrictEqual( actual, expected, 'A' );
	assert.deepStrictEqual( TAUrev, new Float64Array( [ TAU[ 1 ], TAU[ 0 ] ] ), 'TAU' );
});
