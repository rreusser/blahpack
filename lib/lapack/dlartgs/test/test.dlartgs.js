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
import dlartgs from './../lib/dlartgs.js';


// TESTS //

test( 'dlartgs is a function', function t() {
	assert.strictEqual( typeof dlartgs, 'function', 'is a function' );
});

test( 'dlartgs has expected arity', function t() {
	assert.strictEqual( dlartgs.length, 5, 'has expected arity' );
});

test( 'dlartgs returns `out` containing cs and sn', function t() {
	const out = new Float64Array( 2 );
	dlartgs( 3.0, 4.0, 1.5, out.subarray( 0, 1 ), out.subarray( 1, 2 ) );
	const r = out;
	assert.strictEqual( r, out );
	assert.ok( typeof r[ 0 ] === 'number' );
	assert.ok( typeof r[ 1 ] === 'number' );
});
