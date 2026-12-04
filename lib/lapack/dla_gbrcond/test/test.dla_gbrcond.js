/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dla_gbrcond from './../lib/dla_gbrcond.js';


// TESTS //

test( 'dla_gbrcond is a function', function t() {
	assert.strictEqual( typeof dla_gbrcond, 'function', 'is a function' );
});

test( 'dla_gbrcond has expected arity', function t() {
	assert.strictEqual( dla_gbrcond.length, 16, 'has expected arity' );
});

test( 'dla_gbrcond throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dla_gbrcond( 'invalid', 'no-transpose', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1, 1, new Float64Array( 2 ), 1, new Float64Array( 10 ), new Int32Array( 2 ) );
	}, TypeError );
});

test( 'dla_gbrcond throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dla_gbrcond( 'row-major', 'invalid', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1, 1, new Float64Array( 2 ), 1, new Float64Array( 10 ), new Int32Array( 2 ) );
	}, TypeError );
});

test( 'dla_gbrcond throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dla_gbrcond( 'row-major', 'no-transpose', -1, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1, 1, new Float64Array( 2 ), 1, new Float64Array( 10 ), new Int32Array( 2 ) );
	}, RangeError );
});
