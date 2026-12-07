/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zhpr from './../lib/strided.js';

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import upper_stride_2 from './fixtures/upper_stride_2.json' with { type: 'json' };
import zero_element from './fixtures/zero_element.json' with { type: 'json' };
import lower_stride_2 from './fixtures/lower_stride_2.json' with { type: 'json' };
import signedZerosLower from './fixtures/signed_zeros_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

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

// TESTS //

test( 'zhpr is a function', function t() {
	assert.strictEqual( typeof zhpr, 'function' );
});

test( 'zhpr: upper_basic (uplo=U, N=3, alpha=2, unit stride)', function t() {

	const tc = upper_basic;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		1.0,
		4.0,
		0.0,
		3.0,
		-2.0,
		2.0,
		1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const result = zhpr( 'upper', 3, 2.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: lower_basic (uplo=L, N=3, alpha=2, unit stride)', function t() {

	const tc = lower_basic;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		-1.0,
		3.0,
		2.0,
		4.0,
		0.0,
		2.0,
		-1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const result = zhpr( 'lower', 3, 2.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: alpha_zero (alpha=0, no-op)', function t() {

	const tc = alpha_zero;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		1.0,
		4.0,
		0.0,
		3.0,
		-2.0,
		2.0,
		1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 3.0, 1.0 ] );
	const result = zhpr( 'upper', 3, 0.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: n_zero (N=0 quick return)', function t() {

	const tc = n_zero;
	const AP = new Complex128Array( [ 99.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 0.5 ] );
	const result = zhpr( 'upper', 0, 1.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: scalar (N=1, alpha=1.5)', function t() {

	const tc = scalar;
	const AP = new Complex128Array( [ 3.0, 0.0 ] );
	const x = new Complex128Array( [ 2.0, 1.0 ] );
	const result = zhpr( 'upper', 1, 1.5, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: upper_stride_2 (uplo=U, N=3, strideX=2)', function t() {

	const tc = upper_stride_2;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		1.0,
		4.0,
		0.0,
		3.0,
		-2.0,
		2.0,
		1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.5,
		0.0,
		0.0,
		2.0,
		-1.0,
		0.0,
		0.0,
		3.0,
		1.0,
		0.0,
		0.0
	]);
	const result = zhpr( 'upper', 3, 2.0, x, 2, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: zero_element (x[1]=0, exercises skip branch)', function t() {

	const tc = zero_element;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		1.0,
		4.0,
		0.0,
		3.0,
		-2.0,
		2.0,
		1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 3.0, 1.0 ] );
	const result = zhpr( 'upper', 3, 2.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: lower_stride_2 (uplo=L, N=3, strideX=2)', function t() {

	const tc = lower_stride_2;
	const AP = new Complex128Array([
		2.0,
		0.0,
		1.0,
		-1.0,
		3.0,
		2.0,
		4.0,
		0.0,
		2.0,
		-1.0,
		5.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.5,
		0.0,
		0.0,
		2.0,
		-1.0,
		0.0,
		0.0,
		3.0,
		1.0,
		0.0,
		0.0
	]);
	const result = zhpr( 'lower', 3, 2.0, x, 2, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpr: returns AP', function t() {

	const AP = new Complex128Array( [ 1.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 0.0 ] );
	const result = zhpr( 'upper', 1, 1.0, x, 1, 0, AP, 1, 0 );
	assert.strictEqual( result, AP );
});

test( 'zhpr: all zero x leaves AP unchanged except diagonal imaginary forced to zero', function t() { // eslint-disable-line max-len

	const AP = new Complex128Array([
		1.0,
		0.5,
		2.0,
		1.0,
		3.0,
		0.7,
		4.0,
		0.3,
		5.0,
		0.2,
		6.0,
		0.9
	]);
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	zhpr( 'upper', 3, 2.0, x, 1, 0, AP, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assert.strictEqual( APv[ 0 ], 1.0 );
	assert.strictEqual( APv[ 1 ], 0.0 );
	assert.strictEqual( APv[ 2 ], 2.0 );
	assert.strictEqual( APv[ 3 ], 1.0 );
	assert.strictEqual( APv[ 4 ], 3.0 );
	assert.strictEqual( APv[ 5 ], 0.0 );
	assert.strictEqual( APv[ 6 ], 4.0 );
	assert.strictEqual( APv[ 7 ], 0.3 );
	assert.strictEqual( APv[ 8 ], 5.0 );
	assert.strictEqual( APv[ 9 ], 0.2 );
	assert.strictEqual( APv[ 10 ], 6.0 );
	assert.strictEqual( APv[ 11 ], 0.0 );
});

test( 'zhpr: lower with all zero x forces diagonal imaginary to zero', function t() { // eslint-disable-line max-len

	const AP = new Complex128Array([
		1.0,
		0.5,
		2.0,
		1.0,
		3.0,
		0.7,
		4.0,
		0.3,
		5.0,
		0.2,
		6.0,
		0.9
	]);
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	zhpr( 'lower', 3, 2.0, x, 1, 0, AP, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assert.strictEqual( APv[ 0 ], 1.0 );
	assert.strictEqual( APv[ 1 ], 0.0 );
	assert.strictEqual( APv[ 2 ], 2.0 );
	assert.strictEqual( APv[ 3 ], 1.0 );
	assert.strictEqual( APv[ 4 ], 3.0 );
	assert.strictEqual( APv[ 5 ], 0.7 );
	assert.strictEqual( APv[ 6 ], 4.0 );
	assert.strictEqual( APv[ 7 ], 0.0 );
	assert.strictEqual( APv[ 8 ], 5.0 );
	assert.strictEqual( APv[ 9 ], 0.2 );
	assert.strictEqual( APv[ 10 ], 6.0 );
	assert.strictEqual( APv[ 11 ], 0.0 );
});

test( 'zhpr: offset support for x and AP', function t() {

	const AP = new Complex128Array([
		999.0,
		999.0,      // padding (1 complex element)
		3.0,
		0.0            // AP(0,0) = (3,0)
	]);
	const x = new Complex128Array([
		999.0,
		999.0,       // padding (1 complex element)
		2.0,
		1.0            // x(0) = (2,1)
	]);
	zhpr( 'upper', 1, 1.5, x, 1, 1, AP, 1, 1 );
	const APv = reinterpret( AP, 0 );
	assert.strictEqual( APv[ 0 ], 999.0 );
	assert.strictEqual( APv[ 1 ], 999.0 );
	assertClose( APv[ 2 ], 10.5, 1e-14, 'AP[0] real' );
	assert.strictEqual( APv[ 3 ], 0.0 );
});

test( 'zhpr: signed zeros at the mixed real/complex sites (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const x = new Complex128Array( [ 1, 0, -0, 1 ] );
	const AP = new Complex128Array( [ 0.5, 0.5, -0, 0.5, 0.5, 2 ] );
	zhpr( 'lower', 2, 0.5, x, 1, 0, AP, 1, 0 );
	assertReference( reinterpret( AP, 0 ), signedZerosLower.A, 'AP' );
});
