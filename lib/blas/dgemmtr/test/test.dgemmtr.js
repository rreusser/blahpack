/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgemmtr from './../lib/dgemmtr.js';


// TESTS //

test( 'dgemmtr is a function', function t() {
	assert.strictEqual( typeof dgemmtr, 'function', 'is a function' );
});

test( 'dgemmtr has expected arity', function t() {
	assert.strictEqual( dgemmtr.length, 14, 'has expected arity' );
});

test( 'dgemmtr throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgemmtr( 'invalid', 'upper', 'no-transpose', 'no-transpose', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dgemmtr throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'invalid', 'no-transpose', 'no-transpose', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dgemmtr throws TypeError for invalid transa', function t() {
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'upper', 'invalid', 'no-transpose', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dgemmtr throws TypeError for invalid transb', function t() {
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'upper', 'no-transpose', 'invalid', 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dgemmtr throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', -1, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dgemmtr throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', 2, -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2 );
	}, RangeError );
});


test( 'dgemmtr throws RangeError for too-small leading dimensions (column-major)', function t() {
	const A = new Float64Array( 12 );
	const B = new Float64Array( 12 );
	const C = new Float64Array( 16 );
	assert.throws( function throws() {
		dgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 3, B, 3, 0.0, C, 4 );
	}, RangeError, 'LDA < N' );
	assert.throws( function throws() {
		dgemmtr( 'column-major', 'upper', 'transpose', 'no-transpose', 4, 3, 1.0, A, 2, B, 3, 0.0, C, 4 );
	}, RangeError, 'LDA < K' );
	assert.throws( function throws() {
		dgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 4, B, 2, 0.0, C, 4 );
	}, RangeError, 'LDB < K' );
	assert.throws( function throws() {
		dgemmtr( 'column-major', 'upper', 'no-transpose', 'transpose', 4, 3, 1.0, A, 4, B, 3, 0.0, C, 4 );
	}, RangeError, 'LDB < N' );
	assert.throws( function throws() {
		dgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 4, B, 3, 0.0, C, 3 );
	}, RangeError, 'LDC < N' );
});

test( 'dgemmtr throws RangeError for too-small leading dimensions (row-major)', function t() {
	const A = new Float64Array( 12 );
	const B = new Float64Array( 12 );
	const C = new Float64Array( 16 );
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'lower', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 2, B, 4, 0.0, C, 4 );
	}, RangeError, 'LDA < K' );
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'lower', 'transpose', 'no-transpose', 4, 3, 1.0, A, 3, B, 4, 0.0, C, 4 );
	}, RangeError, 'LDA < N' );
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'lower', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 3, B, 3, 0.0, C, 4 );
	}, RangeError, 'LDB < N' );
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'lower', 'no-transpose', 'transpose', 4, 3, 1.0, A, 3, B, 2, 0.0, C, 4 );
	}, RangeError, 'LDB < K' );
	assert.throws( function throws() {
		dgemmtr( 'row-major', 'lower', 'no-transpose', 'no-transpose', 4, 3, 1.0, A, 3, B, 4, 0.0, C, 3 );
	}, RangeError, 'LDC < N' );
});
