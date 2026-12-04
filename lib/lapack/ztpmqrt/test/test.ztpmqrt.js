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
import ztpmqrt from './../lib/ztpmqrt.js';


// TESTS //

test( 'ztpmqrt is a function', function t() {
	assert.strictEqual( typeof ztpmqrt, 'function', 'is a function' );
});

test( 'ztpmqrt has expected arity', function t() {
	assert.strictEqual( ztpmqrt.length, 17, 'has expected arity' );
});

test( 'ztpmqrt throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'invalid', 'left', 'no-transpose', 2, 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, TypeError );
});

test( 'ztpmqrt throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'invalid', 'no-transpose', 2, 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, TypeError );
});

test( 'ztpmqrt throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'invalid', 2, 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, TypeError );
});

test( 'ztpmqrt rejects plain transpose (unitary operator forbids it)', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'transpose', 2, 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, TypeError );
});

test( 'ztpmqrt throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', -1, 2, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'ztpmqrt throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', 2, -1, 2, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'ztpmqrt throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', 2, 2, -1, 2, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'ztpmqrt throws RangeError for L > K', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', 2, 2, 2, 3, 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'ztpmqrt throws RangeError for nb < 1', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', 2, 2, 2, 2, 0, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'ztpmqrt throws RangeError for nb > K', function t() {
	assert.throws( function throws() {
		ztpmqrt( 'column-major', 'left', 'no-transpose', 2, 2, 2, 2, 3, new Complex128Array( 4 ), 3, new Complex128Array( 6 ), 3, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});
