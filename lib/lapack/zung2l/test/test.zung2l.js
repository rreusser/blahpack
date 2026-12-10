/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { reinterpret } from '../../../util.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import base from './../lib/base.js';
import zung2l from './../lib/zung2l.js';


// TESTS //

test( 'zung2l is a function', function t() {
	assert.strictEqual( typeof zung2l, 'function', 'is a function' );
});

test( 'zung2l has expected arity', function t() {
	assert.strictEqual( zung2l.length, 9, 'has expected arity' );
});

test( 'zung2l throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zung2l( 'column-major', -1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zung2l throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zung2l( 'column-major', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zung2l throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		zung2l( 'column-major', new Float64Array( 4 ), new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zung2l: a negative TAU stride with K < N reads the K reflectors (TAU has K elements)', function t() {
	const M = 5;
	const N = 4;
	const K = 2;
	const A0 = new Complex128Array( M * N );
	const A0v = reinterpret( A0, 0 );
	let i;
	for ( i = 0; i < A0v.length; i++ ) {
		A0v[ i ] = Math.sin( ( i * 1.7 ) + 0.3 );
	}
	const TAU = new Complex128Array( [ 1.25, -0.5, 1.5, 0.25 ] );
	const expected = new Complex128Array( A0v );
	const infoExpected = base( M, N, K, expected, 1, M, 0, TAU, 1, 0, new Complex128Array( N * 64 ), 1, 0 );

	// Logical TAU[ i ] at physical index K-1-i:
	const TAUrev = new Complex128Array( [ 1.5, 0.25, 1.25, -0.5 ] );
	const actual = new Complex128Array( A0v );
	const info = zung2l( 'column-major', M, N, K, actual, M, TAUrev, -1, new Complex128Array( N * 64 ) );
	assert.strictEqual( info, infoExpected, 'info' );
	assert.deepStrictEqual( reinterpret( actual, 0 ), reinterpret( expected, 0 ), 'A' );
	assert.deepStrictEqual( reinterpret( TAUrev, 0 ), new Float64Array( [ 1.5, 0.25, 1.25, -0.5 ] ), 'TAU' );
});
