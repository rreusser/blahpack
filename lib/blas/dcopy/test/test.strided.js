/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dcopy from './../lib/strided.js';
import basic from './fixtures/basic.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import negIncx from './fixtures/neg_incx.json' with { type: 'json' };
import unrolled from './fixtures/unrolled.json' with { type: 'json' };


// FUNCTIONS //

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

test( 'dcopy: main export is a function', function t() {
	assert.strictEqual( typeof dcopy, 'function' );
});

test( 'dcopy: N=0 returns y unchanged', function t() {

	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 99, 99, 99 ] );
	const out = dcopy( 0, x, 1, 0, y, 1, 0 );
	assert.strictEqual( out, y );
	assert.deepStrictEqual( toArray( y ), [ 99, 99, 99 ] );
});

test( 'dcopy: throws RangeError for N<0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 99, 99, 99 ] );
	assert.throws( function () {
		dcopy( -1, x, 1, 0, y, 1, 0 );
	}, RangeError );
});

test( 'dcopy: basic copy (N=3, unit stride)', function t() {

	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( 3 );
	const out = dcopy( 3, x, 1, 0, y, 1, 0 );
	assert.strictEqual( out, y, 'returns y' );
	assert.deepStrictEqual( toArray( y ), [ 1, 2, 3 ] );
});

test( 'dcopy: N=1', function t() {
	const x = new Float64Array( [ 42 ] );
	const y = new Float64Array( 1 );
	dcopy( 1, x, 1, 0, y, 1, 0 );
	assert.strictEqual( y[ 0 ], 42 );
});

test( 'dcopy: unrolled path (N=10, unit stride)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 ] );
	const y = new Float64Array( 10 );
	dcopy( 10, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y ), [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 ] );
});

test( 'dcopy: unrolled path (N=7, exact multiple)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7 ] );
	const y = new Float64Array( 7 );
	dcopy( 7, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y ), [ 1, 2, 3, 4, 5, 6, 7 ] );
});

test( 'dcopy: unrolled path (N=14, two blocks)', function t() {
	const x = new Float64Array( 14 );
	const y = new Float64Array( 14 );
	let i;
	for ( i = 0; i < 14; i++ ) {
		x[ i ] = i + 1;
	}
	dcopy( 14, x, 1, 0, y, 1, 0 );
	for ( i = 0; i < 14; i++ ) {
		assert.strictEqual( y[ i ], i + 1 );
	}
});

test( 'dcopy: non-unit stride (strideX=2, strideY=3)', function t() {
	const x = new Float64Array( [ 1, 99, 2, 99, 3 ] );
	const y = new Float64Array( [ 0, 0, 0, 0, 0, 0, 0 ] );
	dcopy( 3, x, 2, 0, y, 3, 0 );
	assert.strictEqual( y[ 0 ], 1 );
	assert.strictEqual( y[ 3 ], 2 );
	assert.strictEqual( y[ 6 ], 3 );
});

test( 'dcopy: negative stride', function t() {
	const x = new Float64Array( [ 3, 2, 1 ] );
	const y = new Float64Array( 3 );
	dcopy( 3, x, -1, 2, y, 1, 0 );
	assert.deepStrictEqual( toArray( y ), [ 1, 2, 3 ] );
});

test( 'dcopy: offsetX and offsetY', function t() {
	const x = new Float64Array( [ 99, 1, 2, 3 ] );
	const y = new Float64Array( [ 99, 99, 0, 0, 0 ] );
	dcopy( 3, x, 1, 1, y, 1, 2 );
	assert.deepStrictEqual( toArray( y ), [ 99, 99, 1, 2, 3 ] );
});

test( 'dcopy: does not modify source', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( 3 );
	dcopy( 3, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 1, 2, 3 ] );
});

test( 'dcopy: fixture basic (N=5, unit stride)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	x.set( [ 1, 2, 3, 4, 5 ] );
	y.set( [ 10, 20, 30, 40, 50 ] );
	dcopy( 5, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 5 ) ), basic.dy );
});

test( 'dcopy: fixture n_zero (quick return leaves y unchanged)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	x.set( [ 1, 2, 3, 4, 5 ] );
	y.set( [ 10, 20, 30, 40, 50 ] );
	dcopy( 0, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 5 ) ), nZero.dy );
});

test( 'dcopy: fixture n_one (N=1)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	x.set( [ 7, 2, 3, 4, 5 ] );
	y.set( [ 99, 20, 30, 40, 50 ] );
	dcopy( 1, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 1 ) ), nOne.dy );
});

test( 'dcopy: fixture stride (strideX=2, strideY=3)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	x[ 0 ] = 1;
	x[ 2 ] = 2;
	x[ 4 ] = 3;
	y[ 0 ] = 10;
	y[ 3 ] = 20;
	y[ 6 ] = 30;
	dcopy( 3, x, 2, 0, y, 3, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 9 ) ), stride.dy );
});

test( 'dcopy: fixture neg_incx (strideX=-1)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	x.set( [ 1, 2, 3 ] );
	y.set( [ 10, 20, 30 ] );
	dcopy( 3, x, -1, 2, y, 1, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 3 ) ), negIncx.dy );
});

test( 'dcopy: fixture unrolled (N=15)', function t() {
	const x = new Float64Array( 20 );
	const y = new Float64Array( 20 );
	let i;
	for ( i = 0; i < 15; i++ ) {
		x[ i ] = i + 1;
		y[ i ] = ( i + 1 ) * 10;
	}
	dcopy( 15, x, 1, 0, y, 1, 0 );
	assert.deepStrictEqual( toArray( y.subarray( 0, 15 ) ), unrolled.dy );
});
