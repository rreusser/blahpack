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
import dsyconvf from './../lib/dsyconvf.js';


// TESTS //

test( 'dsyconvf is a function', function t() {
	assert.strictEqual( typeof dsyconvf, 'function', 'is a function' );
});

test( 'dsyconvf has expected arity', function t() {
	assert.strictEqual( dsyconvf.length, 10, 'has expected arity' );
});

test( 'dsyconvf throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dsyconvf( 'invalid', 'upper', 'convert', 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1 );
	}, TypeError );
});

test( 'dsyconvf throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dsyconvf( 'row-major', 'invalid', 'convert', 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1 );
	}, TypeError );
});

test( 'dsyconvf throws TypeError for invalid way', function t() {
	assert.throws( function throws() {
		dsyconvf( 'row-major', 'upper', 'bogus', 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1 );
	}, TypeError );
});

test( 'dsyconvf throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dsyconvf( 'row-major', 'upper', 'convert', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Int32Array( 2 ), 1 );
	}, RangeError );
});

test( 'dsyconvf throws RangeError for LDA < N', function t() {
	assert.throws( function throws() {
		dsyconvf( 'column-major', 'upper', 'convert', 4, new Float64Array( 16 ), 2, new Float64Array( 4 ), 1, new Int32Array( 4 ), 1 );
	}, RangeError );
});
