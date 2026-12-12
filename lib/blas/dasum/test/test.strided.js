/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dasum from './../lib/strided.js';
import basic from './fixtures/basic.json' with { type: 'json' };
import mixed_signs from './fixtures/mixed_signs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import unrolled from './fixtures/unrolled.json' with { type: 'json' };
import reference_order from './fixtures/reference_order.json' with { type: 'json' };

test( 'dasum: main export is a function', function t() {
	assert.strictEqual( typeof dasum, 'function' );
});

test( 'dasum: basic (N=5, unit stride, all positive)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	assert.strictEqual( dasum( 5, x, 1, 0 ), basic.result );
});

test( 'dasum: mixed signs (N=5, unit stride)', function t() {
	const x = new Float64Array( [ -1, 2, -3, 4, -5 ] );
	assert.strictEqual( dasum( 5, x, 1, 0 ), mixed_signs.result );
});

test( 'dasum: N=0 returns 0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.strictEqual( dasum( 0, x, 1, 0 ), n_zero.result );
});

test( 'dasum: throws RangeError for N<0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function () {
		dasum( -1, x, 1, 0 );
	}, RangeError );
});

test( 'dasum: N=1', function t() {
	const x = new Float64Array( [ 42.0 ] );
	assert.strictEqual( dasum( 1, x, 1, 0 ), n_one.result );
});

test( 'dasum: N=1 with negative value', function t() {
	const x = new Float64Array( [ -7.5 ] );
	assert.strictEqual( dasum( 1, x, 1, 0 ), 7.5 );
});

test( 'dasum: non-unit stride (stride=2)', function t() {
	// x = [1, 99, 2, 99, 3], stride=2 => values 1, 2, 3
	const x = new Float64Array( [ 1, 99, 2, 99, 3 ] );
	assert.strictEqual( dasum( 3, x, 2, 0 ), stride.result );
});

test( 'dasum: a zero stride sums one element N times', function t() {
	const x = new Float64Array( [ -1, 2, 3 ] );
	assert.strictEqual( dasum( 3, x, 0, 0 ), 3.0 );
});

test( 'dasum: a negative stride walks the vector from its offset', function t() {
	const x = new Float64Array( [ 3, -2, 1 ] );
	assert.strictEqual( dasum( 3, x, -1, 2 ), 6.0 );
});

test( 'dasum: unrolled path (N=7, remainder=1 + one block of 6)', function t() {
	const x = new Float64Array( [ 1, -2, 3, -4, 5, -6, 7 ] );

	// Sum of abs = 1+2+3+4+5+6+7 = 28
	assert.strictEqual( dasum( 7, x, 1, 0 ), 28.0 );
});

test( 'dasum: unrolled path (N=6, exact multiple)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );

	// m=0, so remainder loop skipped, one full block
	assert.strictEqual( dasum( 6, x, 1, 0 ), 21.0 );
});

test( 'dasum: unrolled path (N=12, two full blocks)', function t() {
	const x = new Float64Array( [ 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6 ] );

	// Sum = 2*(1+2+3+4+5+6) = 42
	assert.strictEqual( dasum( 12, x, 1, 0 ), 42.0 );
});

test( 'dasum: unrolled path (N=13)', function t() {
	const x = new Float64Array( 13 );
	let i;
	for ( i = 0; i < 13; i++ ) {
		x[ i ] = i + 1;
	}
	// Sum = 13*14/2 = 91
	assert.strictEqual( dasum( 13, x, 1, 0 ), unrolled.result );
});

test( 'dasum: unrolled block adds to the sum left to right, as the reference does', function t() {
	// Reference: DTEMP + DABS(DX(I)) + ... + DABS(DX(I+5)), evaluated left to right: 1 + 1 + 1 + 1 + 1 + 1 + 2^53 = 2^53 + 6; summing the block first rounds to 2^53 + 4.
	const x = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 9007199254740992.0 ] );
	assert.strictEqual( dasum( 7, x, 1, 0 ), reference_order.result );
});

test( 'dasum: all zeros', function t() {
	const x = new Float64Array( 5 );
	assert.strictEqual( dasum( 5, x, 1, 0 ), 0.0 );
});

test( 'dasum: offset', function t() {
	// x = [99, 1, 2, 3], offset=1
	const x = new Float64Array( [ 99, 1, 2, 3 ] );
	assert.strictEqual( dasum( 3, x, 1, 1 ), 6.0 );
});

test( 'dasum: stride=3 with offset', function t() {
	const x = new Float64Array( [ 0, 1, 0, 0, -2, 0, 0, 3, 0 ] );
	// stride=3, offset=1 => values 1, -2, 3 => sum = 6
	assert.strictEqual( dasum( 3, x, 3, 1 ), 6.0 );
});
