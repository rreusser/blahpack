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
import dlaic1 from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlaic1, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dlaic1.strided, 'function', 'has strided method' );
});

test( 'strided throws for invalid job', function t() {
	assert.throws( function throws() {
		const sestpr = new Float64Array( 1 );
		const s = new Float64Array( 1 );
		const c = new Float64Array( 1 );
		dlaic1.strided( 'invalid', 1, new Float64Array( 1 ), 1, 0, 1.0, new Float64Array( 1 ), 1, 0, 1.0, sestpr, s, c ); // eslint-disable-line max-len
	}, TypeError );
});
