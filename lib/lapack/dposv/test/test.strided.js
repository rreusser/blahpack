/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dposv from './../lib/strided.js';
const strided = dposv;

// FIXTURES //

import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_factors from './fixtures/nrhs_zero_factors.json' with { type: 'json' };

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
	for ( i = 0; i < expected.length; i++ ) {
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

test( 'dposv: lower_3x3', function t() {

	const tc = lower_3x3;
	const A = new Float64Array( [ 4, 2, 1, 2, 5, 3, 1, 3, 9 ] );
	const B = new Float64Array( [ 1, 2, 3 ] );
	const info = dposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( B ), tc.x, 1e-14, 'x' );
});

test( 'dposv: upper_3x3', function t() {

	const tc = upper_3x3;
	const A = new Float64Array( [ 4, 2, 1, 2, 5, 3, 1, 3, 9 ] );
	const B = new Float64Array( [ 1, 2, 3 ] );
	const info = dposv( 'upper', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( B ), tc.x, 1e-14, 'x' );
});

test( 'dposv: not_posdef', function t() {

	const tc = not_posdef;
	const A = new Float64Array( [ 1, 2, 3, 2, 1, 4, 3, 4, 1 ] );
	const B = new Float64Array( [ 1, 1, 1 ] );
	const info = dposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
});

test( 'dposv: n_zero', function t() {

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const info = dposv( 'lower', 0, 1, A, 1, 1, 0, B, 1, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dposv: identity', function t() {

	const tc = identity;
	const A = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	const B = new Float64Array( [ 3, 5, 7 ] );
	const info = dposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( B ), tc.x, 1e-14, 'x' );
});

test( 'dposv: multi_rhs', function t() {

	const tc = multi_rhs;
	const A = new Float64Array( [ 4, 2, 1, 2, 5, 3, 1, 3, 9 ] );
	const B = new Float64Array( [ 1, 0, 0, 0, 1, 0 ] );
	const info = dposv( 'lower', 3, 2, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( B ), tc.x, 1e-14, 'x' );
});

test( 'dposv: nrhs_zero', function t() {

	const tc = nrhs_zero;
	const A = new Float64Array( [ 4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 9.0 ] );
	const B = new Float64Array( 3 );
	const info = dposv( 'lower', 3, 0, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
});

// strided validation tests

test( 'dposv: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 3, 1, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dposv: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'upper', -1, 1, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dposv: strided throws RangeError for negative NRHS', function t() {
	assert.throws( function throws() {
		strided( 'upper', 3, -1, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dposv: nrhs_zero_factors (NRHS = 0 still factors A, as the reference does)', function t() {
	const tc = nrhs_zero_factors;
	const A = new Float64Array( [ 4.0, 2.0, -7.0, 5.0 ] );
	const B = new Float64Array( 2 );
	let view;
	let i;

	const info = dposv( 'lower', 2, 0, A, 1, 2, 0, B, 1, 2, 0 );
	assert.equal( info, tc.info, 'info' );
	view = A;
	assert.equal( view.length, tc.a.length, 'a length' );
	for ( i = 0; i < view.length; i++ ) {
		assert.ok( Math.abs( view[ i ] - tc.a[ i ] ) <= 1e-14 * ( ( tc.a[ i ] === 0.0 ) ? 1.0 : Math.abs( tc.a[ i ] ) ), 'a[' + i + ']: expected ' + tc.a[ i ] + ', got ' + view[ i ] );
	}
});
