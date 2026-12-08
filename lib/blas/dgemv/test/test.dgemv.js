/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgemv from './../lib/dgemv.js';


// TESTS //

test( 'dgemv is a function', function t() {
	assert.strictEqual( typeof dgemv, 'function', 'is a function' );
});

test( 'dgemv has expected arity', function t() {
	assert.strictEqual( dgemv.length, 12, 'has expected arity' );
});

test( 'dgemv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgemv( 'invalid', 'no-transpose', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, TypeError );
});

test( 'dgemv throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dgemv( 'row-major', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, TypeError );
});

test( 'dgemv throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgemv( 'row-major', 'no-transpose', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, RangeError );
});

test( 'dgemv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgemv( 'row-major', 'no-transpose', new Float64Array( 4 ), -1, 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, RangeError );
});

test( 'dgemv: with a transpose and negative strides, x has length M and y length N', function t() {
	// A is 3x2 column-major; op(A) = A^T is 2x3, so x has M = 3 entries and y has N = 2.
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	const x = new Float64Array( [ 1.0, 0.0, 10.0, 0.0, 100.0 ] ); // strideX = -2: x = [ 100, 10, 1 ]
	const y = new Float64Array( [ 0.0, 0.0 ] ); // strideY = -1
	dgemv( 'column-major', 'transpose', 3, 2, 1.0, A, 3, x, -2, 0.0, y, -1 );

	// y(1) = 1*100 + 2*10 + 3*1 = 123, y(2) = 4*100 + 5*10 + 6*1 = 456; stored backwards:
	assert.deepStrictEqual( y, new Float64Array( [ 456.0, 123.0 ] ) );
});
