/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zgelqt3 from './../lib/zgelqt3.js';


// TESTS //

test( 'zgelqt3 is a function', function t() {
	assert.strictEqual( typeof zgelqt3, 'function', 'is a function' );
});

test( 'zgelqt3 has expected arity', function t() {
	assert.strictEqual( zgelqt3.length, 7, 'has expected arity' );
});

test( 'zgelqt3 throws TypeError for invalid order', function t() {
	assert.throws( function bad() {
		zgelqt3( 'invalid', 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, TypeError );
});

test( 'zgelqt3 throws RangeError for negative M', function t() {
	assert.throws( function bad() {
		zgelqt3( 'row-major', -1, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, RangeError );
});

test( 'zgelqt3 throws RangeError for negative N', function t() {
	assert.throws( function bad() {
		zgelqt3( 'row-major', 2, -1, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, RangeError );
});

test( 'zgelqt3 throws RangeError when N < M', function t() {
	assert.throws( function bad() {
		zgelqt3( 'column-major', 4, 2, new Complex128Array( 16 ), 4, new Complex128Array( 16 ), 4 );
	}, RangeError );
});

test( 'zgelqt3 throws RangeError when LDA < N for row-major', function t() {
	assert.throws( function bad() {
		zgelqt3( 'row-major', 2, 4, new Complex128Array( 8 ), 2, new Complex128Array( 4 ), 2 );
	}, RangeError );
});

test( 'zgelqt3 throws RangeError when LDA < M for column-major', function t() {
	assert.throws( function bad() {
		zgelqt3( 'column-major', 4, 4, new Complex128Array( 16 ), 2, new Complex128Array( 16 ), 4 );
	}, RangeError );
});

test( 'zgelqt3 throws RangeError when LDT < M', function t() {
	assert.throws( function bad() {
		zgelqt3( 'column-major', 4, 4, new Complex128Array( 16 ), 4, new Complex128Array( 16 ), 2 );
	}, RangeError );
});

test( 'zgelqt3 returns 0 for column-major M=1, N=2', function t() {
	const A = new Complex128Array( 2 );
	A.set( [ 2.0, 0.5 ], 0 );
	A.set( [ 1.5, -0.4 ], 1 );
	const T = new Complex128Array( 1 );
	const info = zgelqt3( 'column-major', 1, 2, A, 1, T, 1 );
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'zgelqt3 returns 0 for row-major M=2, N=4', function t() {
	const A = new Complex128Array( 8 );
	const T = new Complex128Array( 4 );
	A.set( [ 2.0, 0.1 ], 0 );
	A.set( [ 1.5, -0.2 ], 1 );
	A.set( [ 0.5, 0.3 ], 2 );
	A.set( [ -1.0, 0.4 ], 3 );
	A.set( [ 0.7, -0.3 ], 4 );
	A.set( [ 3.0, 0.5 ], 5 );
	A.set( [ 1.1, -0.4 ], 6 );
	A.set( [ 0.4, 0.2 ], 7 );
	const info = zgelqt3( 'row-major', 2, 4, A, 4, T, 2 );
	assert.strictEqual( info, 0, 'returns 0' );
});
