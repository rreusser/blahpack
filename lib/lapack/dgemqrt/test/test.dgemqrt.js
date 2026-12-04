/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgemqrt from './../lib/dgemqrt.js';


// TESTS //

test( 'dgemqrt is a function', function t() {
	assert.strictEqual( typeof dgemqrt, 'function', 'is a function' );
});

test( 'dgemqrt has expected arity', function t() {
	assert.strictEqual( dgemqrt.length, 14, 'has expected arity' );
});

test( 'dgemqrt throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgemqrt( 'invalid', 'left', 'no-transpose', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemqrt throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dgemqrt( 'row-major', 'invalid', 'no-transpose', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemqrt throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dgemqrt( 'row-major', 'left', 'invalid', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemqrt throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgemqrt( 'row-major', 'left', 'no-transpose', -1, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgemqrt throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgemqrt( 'row-major', 'left', 'no-transpose', 2, -1, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgemqrt throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dgemqrt( 'row-major', 'left', 'no-transpose', 2, 2, -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});
