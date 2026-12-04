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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zsytrfAa from './../lib/index.js';
import base from './../lib/base.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zsytrfAa, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zsytrfAa.strided, 'function', 'has strided method' ); // eslint-disable-line max-len
});

test( 'base returns 0 for N=0 (direct call bypassing wrapper short-circuit)', function t() { // eslint-disable-line max-len
	const info = base( 'lower', 0, new Complex128Array( 0 ), 1, 1, 0, new Int32Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info=0 for N=0' );
});
