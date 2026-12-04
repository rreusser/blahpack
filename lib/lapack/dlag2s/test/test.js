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
import dlag2s from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlag2s, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dlag2s.strided, 'function', 'has strided method' );
});

test( 'main export has expected arity', function t() {
	assert.strictEqual( dlag2s.length, 7, 'main has arity 7' );
	assert.strictEqual( dlag2s.strided.length, 10, 'strided has arity 10' );
});
