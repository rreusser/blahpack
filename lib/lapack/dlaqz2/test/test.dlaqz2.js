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
import dlaqz2 from './../lib/dlaqz2.js';


// TESTS //

test( 'dlaqz2 is a function', function t() {
	assert.strictEqual( typeof dlaqz2, 'function', 'is a function' );
});

test( 'dlaqz2 has expected arity', function t() {
	assert.strictEqual( dlaqz2.length, 19, 'has expected arity' );
});

test( 'dlaqz2 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dlaqz2( 'invalid', 2, 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dlaqz2 throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dlaqz2( 'row-major', 2, 2, -1, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2 );
	}, RangeError );
});
