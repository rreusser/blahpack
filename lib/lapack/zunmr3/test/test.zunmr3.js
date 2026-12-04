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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zunmr3 from './../lib/zunmr3.js';


// TESTS //

test( 'zunmr3 is a function', function t() {
	assert.strictEqual( typeof zunmr3, 'function', 'is a function' );
});

test( 'zunmr3 has expected arity', function t() {
	assert.strictEqual( zunmr3.length, 14, 'has expected arity' );
});

test( 'zunmr3 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zunmr3( 'invalid', 'left', 'no-transpose', 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zunmr3 throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		zunmr3( 'row-major', 'invalid', 'no-transpose', 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zunmr3 throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zunmr3( 'row-major', 'left', 'invalid', 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zunmr3 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zunmr3( 'row-major', 'left', 'no-transpose', -1, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zunmr3 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zunmr3( 'row-major', 'left', 'no-transpose', 2, -1, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zunmr3 throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		zunmr3( 'row-major', 'left', 'no-transpose', 2, 2, -1, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // eslint-disable-line max-len
	}, RangeError );
});
