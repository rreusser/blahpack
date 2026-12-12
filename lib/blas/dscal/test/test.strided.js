/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dscal from './../lib/strided.js';


// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import daZero from './fixtures/da_zero.json' with { type: 'json' };
import daOne from './fixtures/da_one.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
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

test( 'dscal: main export is a function', function t() {
	assert.strictEqual( typeof dscal, 'function' );
});

test( 'dscal: N=0 returns x unchanged', function t() {

	const x = new Float64Array( [ 1, 2, 3 ] );
	const out = dscal( 0, 2.0, x, 1, 0 );
	assert.strictEqual( out, x );
	assert.deepStrictEqual( toArray( x ), [ 1, 2, 3 ] );
});

test( 'dscal: throws RangeError for N<0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function () {
		dscal( -1, 2.0, x, 1, 0 );
	}, RangeError );
});

test( 'dscal: basic scaling (N=3, da=2, unit stride)', function t() {

	const x = new Float64Array( [ 1, 2, 3 ] );
	const out = dscal( 3, 2.0, x, 1, 0 );
	assert.strictEqual( out, x, 'returns x' );
	assert.deepStrictEqual( toArray( x ), [ 2, 4, 6 ] );
});

test( 'dscal: N=1', function t() {
	const x = new Float64Array( [ 5 ] );
	dscal( 1, 3.0, x, 1, 0 );
	assert.strictEqual( x[ 0 ], 15.0 );
});

test( 'dscal: da=0 zeros the vector', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	dscal( 3, 0.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 0, 0, 0 ] );
});

test( 'dscal: da=1 is identity', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	dscal( 3, 1.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 1, 2, 3 ] );
});

test( 'dscal: unrolled path (N=7, unit stride)', function t() {
	// N=7: m=2 remainder, then one block of 5
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7 ] );
	dscal( 7, 2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 2, 4, 6, 8, 10, 12, 14 ] );
});

test( 'dscal: unrolled path (N=5, exact multiple)', function t() {
	// M = 5%5 = 0, remainder loop skipped
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	dscal( 5, 3.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 3, 6, 9, 12, 15 ] );
});

test( 'dscal: unrolled path (N=10, two blocks)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 ] );
	dscal( 10, -1.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ -1, -2, -3, -4, -5, -6, -7, -8, -9, -10 ] ); // eslint-disable-line max-len
});

test( 'dscal: non-unit stride (strideX=2)', function t() {
	// x = [1, _, 3, _, 5], strideX=2 → scales x[0], x[2], x[4]
	const x = new Float64Array( [ 1, 99, 3, 99, 5 ] );
	dscal( 3, 2.0, x, 2, 0 );
	assert.deepStrictEqual( toArray( x ), [ 2, 99, 6, 99, 10 ] );
});

test( 'dscal: negative stride', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	dscal( 3, 2.0, x, -1, 2 );
	assert.deepStrictEqual( toArray( x ), [ 2, 4, 6 ] );
});

test( 'dscal: offsetX non-zero', function t() {
	const x = new Float64Array( [ 99, 1, 2, 3 ] );
	dscal( 3, 10.0, x, 1, 1 );
	assert.deepStrictEqual( toArray( x ), [ 99, 10, 20, 30 ] );
});

test( 'dscal: negative da', function t() {
	const x = new Float64Array( [ 1, -2, 3 ] );
	dscal( 3, -2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ -2, 4, -6 ] );
});

test( 'dscal: scales exactly N elements of a longer x (remainder, unrolled and strided paths)', function t() {
	let x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 99, 99, 99, 99, 99 ] );
	dscal( 7, 2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), [ 2, 4, 6, 8, 10, 12, 14, 99, 99, 99, 99, 99 ] );

	x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 99, 99, 99, 99, 99 ] );
	dscal( 10, 2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ).slice( 0, 10 ), [ 2, 4, 6, 8, 10, 12, 14, 16, 18, 20 ] );
	assert.deepStrictEqual( toArray( x ).slice( 10 ), [ 99, 99, 99, 99, 99 ] );

	x = new Float64Array( [ 1, 99, 3, 99, 5, 99, 99 ] );
	dscal( 3, 2.0, x, 2, 0 );
	assert.deepStrictEqual( toArray( x ), [ 2, 99, 6, 99, 10, 99, 99 ] );
});


// REFERENCE FIXTURES (inputs from test/fortran/test_dscal.f90) //

test( 'dscal: fixture basic (N=5, da=2, unit stride)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	dscal( 5, 2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), basic.dx );
});

test( 'dscal: fixture da_zero (N=5, da=0)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	dscal( 5, 0.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), daZero.dx );
});

test( 'dscal: fixture da_one (N=5, da=1)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	dscal( 5, 1.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), daOne.dx );
});

test( 'dscal: fixture n_zero (N=0 quick return)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5 ] );
	dscal( 0, 2.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), nZero.dx );
});

test( 'dscal: fixture n_one (N=1, da=3)', function t() {
	const x = new Float64Array( [ 7 ] );
	dscal( 1, 3.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), nOne.dx );
});

test( 'dscal: fixture stride (N=3, da=4, strideX=2)', function t() {
	const x = new Float64Array( [ 1, 99, 2, 99, 3, 0 ] );
	dscal( 3, 4.0, x, 2, 0 );
	assert.deepStrictEqual( toArray( x ), stride.dx );
});

test( 'dscal: fixture unrolled (N=12, da=3)', function t() {
	const x = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	dscal( 12, 3.0, x, 1, 0 );
	assert.deepStrictEqual( toArray( x ), unrolled.dx );
});
