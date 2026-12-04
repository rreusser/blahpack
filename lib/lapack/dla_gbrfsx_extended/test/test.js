/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dla_gbrfsx_extended from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dla_gbrfsx_extended, 'function', 'main export is a function' ); // eslint-disable-line max-len
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dla_gbrfsx_extended.strided, 'function', 'has strided method' ); // eslint-disable-line max-len
});

test( 'main and strided are distinct functions', function t() {
	assert.notStrictEqual( dla_gbrfsx_extended, dla_gbrfsx_extended.strided, 'layout wrapper is distinct from strided entry point' ); // eslint-disable-line max-len
});
