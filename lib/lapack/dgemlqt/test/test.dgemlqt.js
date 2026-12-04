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
import dgemlqt from './../lib/dgemlqt.js';


// TESTS //

test( 'dgemlqt is a function', function t() {
	assert.strictEqual( typeof dgemlqt, 'function', 'is a function' );
});

test( 'dgemlqt has expected arity', function t() {
	assert.strictEqual( dgemlqt.length, 14, 'has expected arity' );
});

test( 'dgemlqt throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgemlqt( 'invalid', 'left', 'no-transpose', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemlqt throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dgemlqt( 'row-major', 'invalid', 'no-transpose', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemlqt throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dgemlqt( 'row-major', 'left', 'invalid', 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dgemlqt throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgemlqt( 'row-major', 'left', 'no-transpose', -1, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgemlqt throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgemlqt( 'row-major', 'left', 'no-transpose', 2, -1, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgemlqt throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dgemlqt( 'row-major', 'left', 'no-transpose', 2, 2, -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});
