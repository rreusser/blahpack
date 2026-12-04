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
import dlat2s from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlat2s, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dlat2s.strided, 'function', 'has strided method' );
});

test( 'main export has expected arity', function t() {
	assert.strictEqual( dlat2s.length, 7, 'main export has arity 7' );
});

test( 'strided method has expected arity', function t() {
	assert.strictEqual( dlat2s.strided.length, 10, 'strided method has arity 10' );
});
