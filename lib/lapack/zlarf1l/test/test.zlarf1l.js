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
import zlarf1l from './../lib/zlarf1l.js';


// VARIABLES //

const v = new Complex128Array( 4 );
const tau = new Complex128Array( [ 1.0, 0.0 ] );
const C = new Complex128Array( 4 );


// TESTS //

test( 'zlarf1l is a function', function t() {
	assert.strictEqual( typeof zlarf1l, 'function', 'is a function' );
});

test( 'zlarf1l has expected arity', function t() {
	assert.strictEqual( zlarf1l.length, 10, 'has expected arity' );
});

test( 'zlarf1l throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlarf1l( 'invalid', 'left', 2, 2, v, 1, tau, C, 2, null );
	}, TypeError );
});

test( 'zlarf1l throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		zlarf1l( 'row-major', 'invalid', 2, 2, v, 1, tau, C, 2, null );
	}, TypeError );
});

test( 'zlarf1l throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zlarf1l( 'row-major', 'left', -1, 2, v, 1, tau, C, 2, null );
	}, RangeError );
});

test( 'zlarf1l throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlarf1l( 'row-major', 'left', 2, -1, v, 1, tau, C, 2, null );
	}, RangeError );
});

test( 'zlarf1l throws RangeError for a too-small leading dimension', function t() {
	assert.throws( function throws() {
		zlarf1l( 'column-major', 'left', 2, 2, v, 1, tau, C, 1, null );
	}, RangeError );
	assert.throws( function throws() {
		zlarf1l( 'row-major', 'right', 2, 2, v, 1, tau, C, 1, null );
	}, RangeError );
});

test( 'zlarf1l allocates WORK when given null', function t() {
	const out = zlarf1l( 'column-major', 'right', 2, 2, v, 1, tau, C, 2, null );
	assert.strictEqual( out, C, 'returns C' );
});
