/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ztplqt2 from './../lib/ztplqt2.js';


// TESTS //

test( 'ztplqt2 is a function', function t() {
	assert.strictEqual( typeof ztplqt2, 'function', 'is a function' );
});

test( 'ztplqt2 has expected arity', function t() {
	assert.strictEqual( ztplqt2.length, 10, 'has expected arity' );
});

test( 'ztplqt2 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		ztplqt2( 'invalid', 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, TypeError );
});

test( 'ztplqt2 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		ztplqt2( 'column-major', -1, 2, 0, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, RangeError );
});

test( 'ztplqt2 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		ztplqt2( 'column-major', 2, -1, 0, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2 );
	}, RangeError );
});

test( 'ztplqt2 column-major happy path', function t() {
	const A = new Complex128Array( [ 2.0, 0.1, 0.5, -0.2, 0.0, 0.0, 3.0, 0.3 ] );
	const B = new Complex128Array( [ 1.0, 0.4, 0.3, -0.1, 0.5, 0.2, 1.1, 0.3 ] );
	const T = new Complex128Array( 4 );
	const info = ztplqt2( 'column-major', 2, 2, 0, A, 2, B, 2, T, 2 );
	assert.strictEqual( info, 0 );
});
