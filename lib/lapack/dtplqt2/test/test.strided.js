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
import dtplqt2 from './../lib/strided.js';


// TESTS //

test( 'strided is a function', function t() {
	assert.strictEqual( typeof dtplqt2, 'function', 'is a function' );
});

test( 'strided: throws when M is negative', function t() {
	assert.throws( function bad() {
		dtplqt2( -1, 3, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0 );
	}, RangeError );
});

test( 'strided: throws when N is negative', function t() {
	assert.throws( function bad() {
		dtplqt2( 3, -1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0 );
	}, RangeError );
});

test( 'strided: throws when l is out of range', function t() {
	assert.throws( function bad() {
		dtplqt2( 3, 3, 5, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 9 ), 1, 3, 0 );
	}, RangeError );
});

test( 'strided: delegates to base on valid input', function t() {
	const M = 3;
	const N = 3;
	const LD = 3;
	const A = new Float64Array( LD * M );
	const B = new Float64Array( LD * N );
	const T = new Float64Array( LD * M );
	A[ 0 ] = 2.0;
	A[ 1 ] = 0.5;
	A[ 2 ] = 0.25;
	A[ 4 ] = 3.0;
	A[ 5 ] = 0.75;
	A[ 8 ] = 4.0;
	B[ 0 ] = 0.9;
	B[ 1 ] = 0.2;
	B[ 2 ] = 0.6;
	B[ 4 ] = 1.3;
	B[ 5 ] = 0.4;
	B[ 8 ] = 1.1;
	const info = dtplqt2( M, N, 2, A, 1, LD, 0, B, 1, LD, 0, T, 1, LD, 0 );
	assert.strictEqual( info, 0 );
});
