/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import izamax from './../lib/index.js';
import base from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import equal from './fixtures/equal.json' with { type: 'json' };
import negative from './fixtures/negative.json' with { type: 'json' };

// TESTS //

test( 'izamax: main export is a function', function t() {
	assert.strictEqual( typeof izamax, 'function' );
});

test( 'izamax: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof izamax.strided, 'function' );
});

test( 'izamax: basic (n=4, strideX=1)', function t() {

	const tc = basic;
	const zx = new Complex128Array( [ 1, 2, 5, 1, 2, 3, 4, 0 ] );
	const result = base( 4, zx, 1, 0 );
	assert.strictEqual( result, tc.result - 1 );
});

test( 'izamax: n=0 returns -1', function t() {

	const tc = n_zero;
	const zx = new Complex128Array( [ 1, 2 ] );
	const result = base( 0, zx, 1, 0 );
	assert.strictEqual( result, -1 );
	assert.strictEqual( tc.result, 0 );
});

test( 'izamax: n=1 returns 0', function t() {

	const tc = n_one;
	const zx = new Complex128Array( [ 1, 2 ] );
	const result = base( 1, zx, 1, 0 );
	assert.strictEqual( result, tc.result - 1 );
});

test( 'izamax: non-unit stride (strideX=2)', function t() {

	const tc = stride;
	const zx = new Complex128Array([
		1,
		2,      // element 0
		99,
		99,    // element 1
		2,
		3,      // element 2
		99,
		99,    // element 3
		10,
		10     // element 4
	]);
	const result = base( 3, zx, 2, 0 );
	assert.strictEqual( result, tc.result - 1 );
});

test( 'izamax: equal magnitudes returns first', function t() {

	const tc = equal;
	const zx = new Complex128Array( [ 3, 2, 1, 4, 5, 0 ] );
	const result = base( 3, zx, 1, 0 );
	assert.strictEqual( result, tc.result - 1 );
});

test( 'izamax: negative components', function t() {

	const tc = negative;
	const zx = new Complex128Array( [ -3, -4, 1, 1, -2, 5 ] );
	const result = base( 3, zx, 1, 0 );
	assert.strictEqual( result, tc.result - 1 );
});

test( 'izamax: offset support', function t() {

	const zx = new Complex128Array( [ 0, 0, 1, 2, 5, 1, 2, 3, 4, 0 ] );
	const result = base( 4, zx, 1, 1 );
	assert.strictEqual( result, 1 );
});
