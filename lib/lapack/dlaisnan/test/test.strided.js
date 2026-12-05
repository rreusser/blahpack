/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaisnan from './../lib/index.js';
import base from './../lib/strided.js';

// FIXTURES //

import dlaisnan_nan from './fixtures/dlaisnan_nan.json' with { type: 'json' };
import dlaisnan_zero from './fixtures/dlaisnan_zero.json' with { type: 'json' };
import dlaisnan_one from './fixtures/dlaisnan_one.json' with { type: 'json' };
import dlaisnan_inf from './fixtures/dlaisnan_inf.json' with { type: 'json' };

// TESTS //

test( 'dlaisnan: main export is a function', function t() {
	assert.strictEqual( typeof dlaisnan, 'function' );
});

test( 'dlaisnan: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof dlaisnan.strided, 'function' );
});

test( 'dlaisnan: returns true for NaN != NaN', function t() {
	const result = base( NaN, NaN );
	const tc = dlaisnan_nan;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'dlaisnan: returns false for 0 == 0', function t() {
	const result = base( 0.0, 0.0 );
	const tc = dlaisnan_zero;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'dlaisnan: returns false for 1 == 1', function t() {
	const result = base( 1.0, 1.0 );
	const tc = dlaisnan_one;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'dlaisnan: returns false for Inf == Inf', function t() {
	const result = base( Infinity, Infinity );
	const tc = dlaisnan_inf;
	assert.strictEqual( result, tc.result === 1 );
});
