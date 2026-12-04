/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import disnan from './../lib/index.js';
import base from './../lib/strided.js';

// FIXTURES //

import disnan_nan from './fixtures/disnan_nan.json' with { type: 'json' };
import disnan_zero from './fixtures/disnan_zero.json' with { type: 'json' };
import disnan_one from './fixtures/disnan_one.json' with { type: 'json' };
import disnan_inf from './fixtures/disnan_inf.json' with { type: 'json' };
import disnan_neginf from './fixtures/disnan_neginf.json' with { type: 'json' };
import disnan_large from './fixtures/disnan_large.json' with { type: 'json' };

// TESTS //

test( 'disnan: main export is a function', function t() {
	assert.strictEqual( typeof disnan, 'function' );
});

test( 'disnan: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof disnan.strided, 'function' );
});

test( 'disnan: returns true for NaN', function t() {
	const result = base( NaN );
	const tc = disnan_nan;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'disnan: returns false for zero', function t() {
	const result = base( 0.0 );
	const tc = disnan_zero;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'disnan: returns false for one', function t() {
	const result = base( 1.0 );
	const tc = disnan_one;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'disnan: returns false for Infinity', function t() {
	const result = base( Infinity );
	const tc = disnan_inf;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'disnan: returns false for -Infinity', function t() {
	const result = base( -Infinity );
	const tc = disnan_neginf;
	assert.strictEqual( result, tc.result === 1 );
});

test( 'disnan: returns false for large values', function t() {
	const result = base( 1.0e300 );
	const tc = disnan_large;
	assert.strictEqual( result, tc.result === 1 );
});
