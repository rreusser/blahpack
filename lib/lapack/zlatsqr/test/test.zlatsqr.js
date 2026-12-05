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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlatsqr from './../lib/zlatsqr.js';
import workspace from './../lib/workspace.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlatsqr, 'function', 'is a function' );
});

test( 'the function has expected arity', function t() {
	assert.strictEqual( zlatsqr.length, 10, 'has expected arity' );
});

test( 'the function throws a TypeError for an invalid order', function t() {
	assert.throws( function throws() {
		zlatsqr( 'invalid', 2, 2, 1, 1, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, TypeError );
});

test( 'the function throws a RangeError for a negative M', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', -1, 0, 1, 1, new Complex128Array( 4 ), 1, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for a negative N', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 2, -1, 1, 1, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError when M < N', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 2, 3, 2, 2, new Complex128Array( 6 ), 2, new Complex128Array( 6 ), 2, new Complex128Array( 6 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for mb < 1', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 4, 2, 0, 1, new Complex128Array( 8 ), 4, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for nb < 1', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 4, 2, 2, 0, new Complex128Array( 8 ), 4, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for nb > N', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 4, 2, 2, 3, new Complex128Array( 8 ), 4, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for LDA too small (column-major)', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 4, 2, 2, 1, new Complex128Array( 8 ), 1, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for LDA too small (row-major)', function t() {
	assert.throws( function throws() {
		zlatsqr( 'row-major', 4, 2, 2, 1, new Complex128Array( 8 ), 1, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function throws a RangeError for LDT < nb (column-major)', function t() {
	assert.throws( function throws() {
		zlatsqr( 'column-major', 4, 2, 2, 2, new Complex128Array( 8 ), 4, new Complex128Array( 4 ), 1, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'the function returns 0 for a quick-return case (M=0)', function t() {
	const info = zlatsqr( 'column-major', 0, 0, 1, 1, new Complex128Array( 1 ), 1, new Complex128Array( 1 ), 1, new Complex128Array( 1 ) );
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'the function works in column-major layout for a small TSQR case', function t() {

	// 4x2 matrix in column-major; mb=8 (>= M) routes to zgeqrt fallback.
	const A = new Complex128Array( [ 1.0, 0.1, 2.0, -0.1, 3.0, 0.2, 4.0, -0.2, 0.5, 0.05, 1.5, -0.15, 2.5, 0.25, 3.5, -0.25 ] ); // eslint-disable-line max-len
	const T = new Complex128Array( 4 );
	const WORK = new Complex128Array( 4 );
	const info = zlatsqr( 'column-major', 4, 2, 8, 2, A, 4, T, 2, WORK );
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'the function works in row-major layout for a small TSQR case', function t() {

	// 4x2 matrix; row-major just sets the strides, then base sees a non-column-major layout. Use mb >= M to route to the zgeqrt fallback.
	const A = new Complex128Array( 8 );
	const T = new Complex128Array( 4 );
	const WORK = new Complex128Array( 4 );
	const info = zlatsqr( 'row-major', 4, 2, 8, 2, A, 2, T, 2, WORK );
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'a null WORK allocates the reference LWMIN (LAPACK 3.12.1: 1 when min(M,N) = 0, else nb*N)', function t() {
	assert.strictEqual( workspace( 0, 3, 2, null ).WORK.length, 1, 'M = 0' );
	assert.strictEqual( workspace( 4, 0, 1, null ).WORK.length, 1, 'N = 0' );
	assert.strictEqual( workspace( 8, 3, 2, null ).WORK.length, 6, 'nb*N' );
});

test( 'the function returns 0 for N = 0 with M > 0 and a null WORK', function t() {
	const info = zlatsqr( 'column-major', 4, 0, 1, 1, new Complex128Array( 1 ), 4, new Complex128Array( 1 ), 1, null );
	assert.strictEqual( info, 0, 'returns 0' );
});
