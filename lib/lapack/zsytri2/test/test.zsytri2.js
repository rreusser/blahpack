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
import zsytri2 from './../lib/zsytri2.js';


// TESTS //

test( 'zsytri2 is a function', function t() {
	assert.strictEqual( typeof zsytri2, 'function', 'is a function' );
});

test( 'zsytri2 has expected arity', function t() {
	assert.strictEqual( zsytri2.length, 8, 'has expected arity' );
});

test( 'zsytri2 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zsytri2( 'invalid', 'upper', 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, null );
	}, TypeError );
});

test( 'zsytri2 throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zsytri2( 'row-major', 'invalid', 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, null );
	}, TypeError );
});

test( 'zsytri2 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zsytri2( 'row-major', 'upper', -1, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, null );
	}, RangeError );
});

test( 'zsytri2 throws RangeError for LDA < max(1,N)', function t() {
	assert.throws( function throws() {
		zsytri2( 'column-major', 'upper', 3, new Complex128Array( 9 ), 2, new Int32Array( 3 ), 1, null );
	}, RangeError );
});

test( 'zsytri2 returns 0 for N=0 quick return', function t() {
	const info = zsytri2( 'column-major', 'upper', 0, new Complex128Array( 1 ), 1, new Int32Array( 0 ), 1, null );
	assert.strictEqual( info, 0, 'info is 0' );
});

test( 'zsytri2 allocates the reference\'s blocked-path workspace when WORK is null', function t() {
	let A, info;
	A = new Complex128Array( [ 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0 ] );
	info = zsytri2( 'column-major', 'upper', 2, A, 2, new Int32Array( [ 0, 1 ] ), 1, null );
	assert.strictEqual( info, 0, 'info is 0' );
	assert.strictEqual( new Float64Array( A.buffer )[ 0 ], 0.5, 'A(0,0)' );
	assert.strictEqual( new Float64Array( A.buffer )[ 6 ], 0.25, 'A(1,1)' );
});
