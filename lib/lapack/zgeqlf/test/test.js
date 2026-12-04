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
import zgeqlf from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zgeqlf, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zgeqlf.strided, 'function', 'has strided method' );
});

test( 'main export and strided method are distinct functions', function t() {
	assert.notStrictEqual( zgeqlf, zgeqlf.strided, 'are distinct' );
	assert.strictEqual( typeof zgeqlf.strided, 'function', 'strided is a function' ); // eslint-disable-line max-len
});
