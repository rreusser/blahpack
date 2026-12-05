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
import dla_syamv from './../lib/dla_syamv.js';


// TESTS //

test( 'dla_syamv is a function', function t() {
	assert.strictEqual( typeof dla_syamv, 'function', 'is a function' );
});

test( 'dla_syamv has expected arity', function t() {
	assert.strictEqual( dla_syamv.length, 11, 'has expected arity' );
});

test( 'dla_syamv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dla_syamv( 'invalid', 'upper', 2, 1.0, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, TypeError );
});

test( 'dla_syamv throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dla_syamv( 'column-major', 'invalid', 2, 1.0, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, TypeError );
});

test( 'dla_syamv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dla_syamv( 'column-major', 'upper', -1, 1.0, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, 0.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'dla_syamv throws RangeError for LDA < max(1,N)', function t() {
	assert.throws( function throws() {
		dla_syamv( 'column-major', 'upper', 3, 1.0, new Float64Array( 9 ), 2, new Float64Array( 3 ), 1, 0.0, new Float64Array( 3 ), 1 );
	}, RangeError );
});

test( 'dla_syamv throws RangeError for strideX === 0', function t() {
	assert.throws( function throws() {
		dla_syamv( 'column-major', 'upper', 2, 1.0, new Float64Array( 4 ), 2, new Float64Array( 2 ), 0, 0.0, new Float64Array( 2 ), 1 );
	}, RangeError );
});

test( 'dla_syamv throws RangeError for strideY === 0', function t() {
	assert.throws( function throws() {
		dla_syamv( 'column-major', 'upper', 2, 1.0, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, 0.0, new Float64Array( 2 ), 0 );
	}, RangeError );
});

test( 'dla_syamv: row-major basic call returns y', function t() {
	const A = new Float64Array( [ 1.0, 2.0, 2.0, 3.0 ] );
	const x = new Float64Array( [ 1.0, -1.0 ] );
	const y = new Float64Array( [ 0.0, 0.0 ] );
	const out = dla_syamv( 'row-major', 'upper', 2, 1.0, A, 2, x, 1, 0.0, y, 1 );
	assert.strictEqual( out, y, 'returns y' );
});
