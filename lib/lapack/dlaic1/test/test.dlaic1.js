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
import dlaic1 from './../lib/dlaic1.js';


// TESTS //

test( 'dlaic1 is a function', function t() {
	assert.strictEqual( typeof dlaic1, 'function', 'is a function' );
});

test( 'dlaic1 has expected arity', function t() {
	assert.strictEqual( dlaic1.length, 11, 'has expected arity' );
});
