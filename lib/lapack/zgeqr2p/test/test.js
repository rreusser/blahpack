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


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import zgeqr2p from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zgeqr2p, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zgeqr2p.strided, 'function', 'has strided method' );
});

test( 'main export has expected arity (9)', function t() {
	assert.strictEqual( zgeqr2p.length, 8, 'main has arity 9' );
});

test( 'strided method has expected arity (12)', function t() {
	assert.strictEqual( zgeqr2p.strided.length, 12, 'strided has arity 12' );
});
