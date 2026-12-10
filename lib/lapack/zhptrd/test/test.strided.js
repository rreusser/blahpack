/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhptrd from './../lib/strided.js';

// FIXTURES //

import zhptrd_4x4_upper from './fixtures/zhptrd_4x4_upper.json' with { type: 'json' };
import zhptrd_4x4_lower from './fixtures/zhptrd_4x4_lower.json' with { type: 'json' };
import zhptrd_1x1 from './fixtures/zhptrd_1x1.json' with { type: 'json' };
import zhptrd_0x0 from './fixtures/zhptrd_0x0.json' with { type: 'json' };
import zhptrd_4x4_lower_tau_pad from './fixtures/zhptrd_4x4_lower_tau_pad.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {

	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = Math.abs( actual - expected ) / denom;
	assert.ok( relErr <= tol, msg + ': got ' + actual + ' expected ' + expected );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;

	assert.equal( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Asserts that two arrays are equal element-wise, by value (+0 equals -0): the translation reproduces the reference's rounding (CONVENTIONS T1).
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: got ' + actual[ i ] + ' expected ' + expected[ i ] );
	}
}

/**
* Converts a typed array slice to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @param {NonNegativeInteger} start - start index
* @param {NonNegativeInteger} end - end index
* @returns {Array} output array
*/
function toArray( arr, start, end ) {
	const out = [];
	let i;

	for ( i = start; i < end; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zhptrd: upper, 4x4', function t() {

	const tc = zhptrd_4x4_upper;
	const AP = new Complex128Array([
		4,
		0,
		1,
		-1,
		2,
		0,
		-2,
		1,
		0,
		0,
		3,
		0,
		2,
		0,
		1,
		-1,
		-2,
		-1,
		-1,
		0
	]);
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );
	const info = zhptrd( 'upper', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( d, 0, 4 ), tc.D, 'D' );
	assertArrayEqual( toArray( e, 0, 3 ), tc.E, 'E' );
	const tauv = reinterpret( TAU, 0 );
	assertArrayEqual( toArray( tauv, 0, 6 ), tc.TAU, 'TAU' );
	const apv = reinterpret( AP, 0 );
	assertArrayEqual( toArray( apv, 0, 20 ), tc.AP, 'AP' );
});

test( 'zhptrd: lower, 4x4', function t() {

	const tc = zhptrd_4x4_lower;
	const AP = new Complex128Array([
		4,
		0,
		1,
		1,
		-2,
		-1,
		2,
		0,
		2,
		0,
		0,
		0,
		1,
		-1,
		3,
		0,
		-2,
		1,
		-1,
		0
	]);
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );
	const info = zhptrd( 'lower', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( d, 0, 4 ), tc.D, 'D' );
	assertArrayEqual( toArray( e, 0, 3 ), tc.E, 'E' );
	const tauv = reinterpret( TAU, 0 );
	assertArrayEqual( toArray( tauv, 0, 6 ), tc.TAU, 'TAU' );
	const apv = reinterpret( AP, 0 );
	assertArrayEqual( toArray( apv, 0, 20 ), tc.AP, 'AP' );
});

test( 'zhptrd: lower, 4x4, leaves TAU past TAU(N-1) unchanged', function t() {

	const tc = zhptrd_4x4_lower_tau_pad;
	const AP = new Complex128Array([
		4,
		0,
		1,
		1,
		-2,
		-1,
		2,
		0,
		2,
		0,
		0,
		0,
		1,
		-1,
		3,
		0,
		-2,
		1,
		-1,
		0
	]);
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 9.5, -3.25 ] );
	const info = zhptrd( 'lower', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( d, 0, 4 ), tc.D, 'D' );
	assertArrayEqual( toArray( e, 0, 3 ), tc.E, 'E' );
	const tauv = reinterpret( TAU, 0 );
	assertArrayEqual( toArray( tauv, 0, 8 ), tc.TAU, 'TAU' );
	const apv = reinterpret( AP, 0 );
	assertArrayEqual( toArray( apv, 0, 20 ), tc.AP, 'AP' );
});

test( 'zhptrd: N=1', function t() {

	const tc = zhptrd_1x1;
	const AP = new Complex128Array( [ 5, 0 ] );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 0 );
	const TAU = new Complex128Array( 0 );
	const info = zhptrd( 'upper', 1, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( d, 0, 1 ), tc.D, 1e-13, 'D' );
});

test( 'zhptrd: N=0', function t() {

	const tc = zhptrd_0x0;
	const AP = new Complex128Array( 0 );
	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );
	const TAU = new Complex128Array( 0 );
	const info = zhptrd( 'upper', 0, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zhptrd: upper, already real tridiagonal (all reflectors are identity, tau = 0)', function t() {

	// Packed upper: a11, a12, a22, a13, a23, a33, a14, a24, a34, a44
	const AP = new Complex128Array( [ 4, 0, 1, 0, 3, 0, 0, 0, 2, 0, 5, 0, 0, 0, 0, 0, -1, 0, 6, 0 ] );
	const expected = toArray( reinterpret( AP, 0 ), 0, 20 );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( [ 9, 9, 9, 9, 9, 9 ] );
	const info = zhptrd( 'upper', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, 0 );
	assertArrayClose( toArray( d, 0, 4 ), [ 4, 3, 5, 6 ], 0, 'D' );
	assertArrayClose( toArray( e, 0, 3 ), [ 1, 2, -1 ], 0, 'E' );
	assertArrayClose( toArray( reinterpret( TAU, 0 ), 0, 6 ), [ 0, 0, 0, 0, 0, 0 ], 0, 'TAU' );
	assertArrayClose( toArray( reinterpret( AP, 0 ), 0, 20 ), expected, 0, 'AP' );
});

test( 'zhptrd: lower, already real tridiagonal (all reflectors are identity, tau = 0)', function t() {

	// Packed lower: a11, a21, a31, a41, a22, a32, a42, a33, a43, a44
	const AP = new Complex128Array( [ 4, 0, 1, 0, 0, 0, 0, 0, 3, 0, 2, 0, 0, 0, 5, 0, -1, 0, 6, 0 ] );
	const expected = toArray( reinterpret( AP, 0 ), 0, 20 );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( [ 9, 9, 9, 9, 9, 9 ] );
	const info = zhptrd( 'lower', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );
	assert.equal( info, 0 );
	assertArrayClose( toArray( d, 0, 4 ), [ 4, 3, 5, 6 ], 0, 'D' );
	assertArrayClose( toArray( e, 0, 3 ), [ 1, 2, -1 ], 0, 'E' );
	assertArrayClose( toArray( reinterpret( TAU, 0 ), 0, 6 ), [ 0, 0, 0, 0, 0, 0 ], 0, 'TAU' );
	assertArrayClose( toArray( reinterpret( AP, 0 ), 0, 20 ), expected, 0, 'AP' );
});
