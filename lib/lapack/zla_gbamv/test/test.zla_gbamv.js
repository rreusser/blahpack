/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, camelcase */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_gbamv from './../lib/zla_gbamv.js';


// TESTS //

test( 'zla_gbamv is a function', function t() {
	assert.strictEqual( typeof zla_gbamv, 'function', 'is a function' );
});

test( 'zla_gbamv has expected arity', function t() {
	assert.strictEqual( zla_gbamv.length, 14, 'has expected arity' );
});

test( 'zla_gbamv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'invalid', 'no-transpose', 2, 2, 0, 0, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, TypeError );
});

test( 'zla_gbamv throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'bogus', 2, 2, 0, 0, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, TypeError );
});

test( 'zla_gbamv throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'no-transpose', -1, 2, 0, 0, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'zla_gbamv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'no-transpose', 2, -1, 0, 0, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'zla_gbamv throws RangeError for negative kl', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'no-transpose', 2, 2, -1, 0, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'zla_gbamv throws RangeError for negative ku', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'no-transpose', 2, 2, 0, -1, 1.0, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, 1.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'zla_gbamv throws RangeError for LDAB < kl+ku+1', function t() {
	assert.throws( function throws() {
		zla_gbamv( 'column-major', 'no-transpose', 3, 3, 1, 1, 1.0, new Complex128Array( 9 ), 2, new Complex128Array( 3 ), 1, 1.0, new Float64Array( 3 ), 1 );
	}, RangeError );
});

test( 'zla_gbamv: negative strides read x and y backwards (ticket 0005)', function t() {
	const AB = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const x = new Complex128Array( [ 2.0, 0.0, 4.0, 0.0, 6.0, 0.0 ] );
	const y = new Float64Array( 3 );

	// Diagonal A = diag(1, 2, 3); logical x = [6, 4, 2]:
	zla_gbamv( 'column-major', 'no-transpose', 3, 3, 0, 0, 1.0, AB, 1, x, -1, 0.0, y, 1 );
	assert.deepStrictEqual( Array.from( y ), [ 6.0, 8.0, 6.0 ] );

	// Logical y = [2, 8, 18], stored backwards:
	y.fill( 0.0 );
	zla_gbamv( 'column-major', 'no-transpose', 3, 3, 0, 0, 1.0, AB, 1, x, 1, 0.0, y, -1 );
	assert.deepStrictEqual( Array.from( y ), [ 18.0, 8.0, 2.0 ] );
});
