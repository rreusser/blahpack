/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtpmlqt from './../lib/dtpmlqt.js';


// TESTS //

test( 'dtpmlqt is a function', function t() {
	assert.strictEqual( typeof dtpmlqt, 'function', 'is a function' );
});

test( 'dtpmlqt has expected arity', function t() {
	assert.strictEqual( dtpmlqt.length, 17, 'has expected arity' );
});

test( 'dtpmlqt throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'invalid', 'left', 'no-transpose', 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dtpmlqt throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'row-major', 'invalid', 'no-transpose', 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dtpmlqt throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'row-major', 'left', 'invalid', 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dtpmlqt throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'row-major', 'left', 'no-transpose', -1, 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dtpmlqt throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'row-major', 'left', 'no-transpose', 2, -1, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dtpmlqt throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dtpmlqt( 'row-major', 'left', 'no-transpose', 2, 2, -1, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});
