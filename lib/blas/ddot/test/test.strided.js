/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import ddot from './../lib/strided.js';
import basic from './fixtures/basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import neg_inc from './fixtures/neg_inc.json' with { type: 'json' };
import orthogonal from './fixtures/orthogonal.json' with { type: 'json' };
import unrolled from './fixtures/unrolled.json' with { type: 'json' };
import reference_order from './fixtures/reference_order.json' with { type: 'json' };

test( 'ddot: main export is a function', function t() {
	assert.strictEqual( typeof ddot, 'function' );
});

test( 'ddot: N=0 returns 0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	assert.strictEqual( ddot( 0, x, 1, 0, y, 1, 0 ), n_zero.result );
});

test( 'ddot: throws RangeError for N<0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	assert.throws( function () {
		ddot( -1, x, 1, 0, y, 1, 0 );
	}, RangeError );
});

test( 'ddot: basic dot product (N=3, unit stride)', function t() {
	// 1*4 + 2*5 + 3*6 = 4 + 10 + 18 = 32
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	assert.strictEqual( ddot( 3, x, 1, 0, y, 1, 0 ), 32.0 );
});

test( 'ddot: basic dot product (N=5, reference fixture)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	const y = new Float64Array( [ 2, 3, 4, 5, 6 ] );
	assert.strictEqual( ddot( 5, x, 1, 0, y, 1, 0 ), basic.result );
});

test( 'ddot: N=1', function t() {
	// Fortran: dx(1) = 3, dy(1) = 7 (the rest left over from the basic case)
	const x = new Float64Array( [ 3, 2, 3, 4, 5 ] );
	const y = new Float64Array( [ 7, 3, 4, 5, 6 ] );
	assert.strictEqual( ddot( 1, x, 1, 0, y, 1, 0 ), n_one.result );
});

test( 'ddot: unrolled path (N>=5, unit stride)', function t() {
	// N=7: remainder m=2, then one unrolled block of 5
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7 ] );
	const y = new Float64Array( [ 1, 1, 1, 1, 1, 1, 1 ] );

	// Sum = 1+2+3+4+5+6+7 = 28
	assert.strictEqual( ddot( 7, x, 1, 0, y, 1, 0 ), 28.0 );
});

test( 'ddot: unrolled path (N=5, exact multiple)', function t() {
	// M = 5%5 = 0, so remainder loop doesn't execute
	const x = new Float64Array( [ 2, 2, 2, 2, 2 ] );
	const y = new Float64Array( [ 3, 3, 3, 3, 3 ] );
	assert.strictEqual( ddot( 5, x, 1, 0, y, 1, 0 ), 30.0 );
});

test( 'ddot: unrolled path (N=10, two blocks)', function t() {
	const x = new Float64Array( 10 );
	const y = new Float64Array( 10 );
	let i;
	for ( i = 0; i < 10; i++ ) {
		x[ i ] = i + 1;
		y[ i ] = 1;
	}
	// Sum = 1+2+...+10 = 55
	assert.strictEqual( ddot( 10, x, 1, 0, y, 1, 0 ), 55.0 );
});

test( 'ddot: unrolled path (N=12, reference fixture)', function t() {
	const x = new Float64Array( 12 );
	const y = new Float64Array( 12 );
	let i;
	for ( i = 0; i < 12; i++ ) {
		x[ i ] = i + 1;
		y[ i ] = 2 * ( i + 1 );
	}
	assert.strictEqual( ddot( 12, x, 1, 0, y, 1, 0 ), unrolled.result );
});

test( 'ddot: unrolled block adds to the sum left to right, as the reference does', function t() {
	// Reference: DTEMP + DX(I)*DY(I) + ... + DX(I+4)*DY(I+4), evaluated left to right: (((((1 + 1e16) + 1) - 1e16) + 1) + 1) = 2; summing the block first gives 1 + 2 = 3.
	const x = new Float64Array( [ 1.0, 1.0e16, 1.0, -1.0e16, 1.0, 1.0 ] );
	const y = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
	assert.strictEqual( ddot( 6, x, 1, 0, y, 1, 0 ), reference_order.result );
});

test( 'ddot: non-unit stride (strideX=2)', function t() {
	// x = [1, _, 3, _, 5], strideX=2 → values 1, 3, 5
	// y = [2, 4, 6], strideY=1
	// Dot = 1*2 + 3*4 + 5*6 = 2 + 12 + 30 = 44
	const x = new Float64Array( [ 1, 99, 3, 99, 5 ] );
	const y = new Float64Array( [ 2, 4, 6 ] );
	assert.strictEqual( ddot( 3, x, 2, 0, y, 1, 0 ), 44.0 );
});

test( 'ddot: strideX=2, strideY=2 (reference fixture)', function t() {
	const x = new Float64Array( [ 1, 0, 2, 0, 3 ] );
	const y = new Float64Array( [ 4, 0, 5, 0, 6 ] );
	assert.strictEqual( ddot( 3, x, 2, 0, y, 2, 0 ), stride.result );
});

test( 'ddot: strideX=-1 (reference fixture)', function t() {
	// Fortran INCX=-1 starts at DX(3): 3*4 + 2*5 + 1*6 = 28
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	assert.strictEqual( ddot( 3, x, -1, 2, y, 1, 0 ), neg_inc.result );
});

test( 'ddot: negative stride', function t() {
	// x = [3, 2, 1], strideX=-1, offsetX=2 → reads x[2],x[1],x[0] = 1,2,3
	// y = [4, 5, 6], strideY=1
	// Dot = 1*4 + 2*5 + 3*6 = 32
	const x = new Float64Array( [ 3, 2, 1 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	assert.strictEqual( ddot( 3, x, -1, 2, y, 1, 0 ), 32.0 );
});

test( 'ddot: offsetX and offsetY', function t() {
	// x = [_, 1, 2, 3], offsetX=1
	// y = [_, _, 4, 5, 6], offsetY=2
	const x = new Float64Array( [ 99, 1, 2, 3 ] );
	const y = new Float64Array( [ 99, 99, 4, 5, 6 ] );
	assert.strictEqual( ddot( 3, x, 1, 1, y, 1, 2 ), 32.0 );
});

test( 'ddot: orthogonal vectors', function t() {
	const x = new Float64Array( [ 1, 0 ] );
	const y = new Float64Array( [ 0, 1 ] );
	assert.strictEqual( ddot( 2, x, 1, 0, y, 1, 0 ), orthogonal.result );
});
