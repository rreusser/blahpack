/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zgemv from './../lib/zgemv.js';


// TESTS //

test( 'zgemv is a function', function t() {
	assert.strictEqual( typeof zgemv, 'function', 'is a function' );
});

test( 'zgemv has expected arity', function t() {
	assert.strictEqual( zgemv.length, 12, 'has expected arity' );
});

test( 'zgemv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zgemv( 'invalid', 'no-transpose', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, TypeError );
});

test( 'zgemv throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zgemv( 'row-major', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, TypeError );
});

test( 'zgemv throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zgemv( 'row-major', 'no-transpose', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, RangeError );
});

test( 'zgemv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zgemv( 'row-major', 'no-transpose', new Float64Array( 4 ), -1, 2, new Float64Array( 4 ), 2, 2, 1, 2, 2, 1 );
	}, RangeError );
});

test( 'zgemv: with a transpose and negative strides, x has length M and y length N', function t() {
	// A is 3x2 column-major (real entries); op(A) = A^T is 2x3, so x has M = 3 entries and y has N = 2.
	const A = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0, 5.0, 0.0, 6.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 100.0, 0.0 ] ); // strideX = -2
	const y = new Complex128Array( 2 ); // strideY = -1
	zgemv( 'column-major', 'transpose', 3, 2, new Complex128( 1.0, 0.0 ), A, 3, x, -2, new Complex128( 0.0, 0.0 ), y, -1 );

	// y(1) = 123, y(2) = 456; stored backwards:
	assert.deepStrictEqual( new Float64Array( y.buffer ), new Float64Array( [ 456.0, 0.0, 123.0, 0.0 ] ) );
});
