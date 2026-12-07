/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines, max-statements-per-line, require-jsdoc, max-len, max-statements */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsptrf from '../../zsptrf/lib/base.js';
import zsptri from './../lib/strided.js';

// VARIABLES //

// FIXTURES //

import n1_upper from './fixtures/n1_upper.json' with { type: 'json' };
import n1_lower from './fixtures/n1_lower.json' with { type: 'json' };
import _3x3_upper from './fixtures/3x3_upper.json' with { type: 'json' };
import _3x3_lower from './fixtures/3x3_lower.json' with { type: 'json' };
import _4x4_upper_indef from './fixtures/4x4_upper_indef.json' with { type: 'json' };
import _4x4_lower_indef from './fixtures/4x4_lower_indef.json' with { type: 'json' };
import singular_lower from './fixtures/singular_lower.json' with { type: 'json' };
import _4x4_upper_swap from './fixtures/4x4_upper_swap.json' with { type: 'json' };
import _4x4_lower_swap from './fixtures/4x4_lower_swap.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import real_n1_upper from './fixtures/real_n1_upper.json' with { type: 'json' };
import real_n1_lower from './fixtures/real_n1_lower.json' with { type: 'json' };
import real_2x2_pivot_upper from './fixtures/real_2x2_pivot_upper.json' with { type: 'json' };
import real_2x2_pivot_lower from './fixtures/real_2x2_pivot_lower.json' with { type: 'json' };
import complex_2x2_pivot_upper from './fixtures/complex_2x2_pivot_upper.json' with { type: 'json' };
import complex_2x2_pivot_lower from './fixtures/complex_2x2_pivot_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two floating-point numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - error message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - error message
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
* @param {TypedArray} arr - typed array
* @returns {Array} plain array
*/
function toArray( arr ) {
	let i;
	const out = [];
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zsptri is a function', function t() {
	assert.equal( typeof zsptri, 'function' );
});

test( 'zsptri: n0 (quick return)', function t() {

	const AP = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const WORK = new Complex128Array( 0 );
	const info = zsptri( 'upper', 0, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zsptri: n1_upper', function t() {

	const tc = n1_upper;
	const AP = new Complex128Array( [ 4.0, 2.0 ] );
	const IPIV = new Int32Array( 1 );
	const WORK = new Complex128Array( 1 );
	zsptrf( 'upper', 1, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'upper', 1, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: n1_lower', function t() {

	const tc = n1_lower;
	const AP = new Complex128Array( [ 3.0, -1.0 ] );
	const IPIV = new Int32Array( 1 );
	const WORK = new Complex128Array( 1 );
	zsptrf( 'lower', 1, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'lower', 1, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: 3x3_upper', function t() {

	const tc = _3x3_upper;
	const AP = new Complex128Array([
		2.0,
		1.0,
		1.0,
		2.0,
		3.0,
		1.0,
		3.0,
		-1.0,
		2.0,
		1.0,
		4.0,
		-2.0
	]);
	const IPIV = new Int32Array( 3 );
	const WORK = new Complex128Array( 3 );
	zsptrf( 'upper', 3, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'upper', 3, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: 3x3_lower', function t() {

	const tc = _3x3_lower;
	const AP = new Complex128Array([
		2.0,
		1.0,
		1.0,
		2.0,
		3.0,
		-1.0,
		3.0,
		1.0,
		2.0,
		1.0,
		4.0,
		-2.0
	]);
	const IPIV = new Int32Array( 3 );
	const WORK = new Complex128Array( 3 );
	zsptrf( 'lower', 3, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'lower', 3, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: 4x4_upper_indef (2x2 pivots)', function t() {

	const tc = _4x4_upper_indef;
	const AP = new Complex128Array([
		0.0,
		0.0,
		1.0,
		1.0,
		0.0,
		0.0,
		2.0,
		-1.0,
		4.0,
		2.0,
		0.0,
		0.0,
		3.0,
		0.5,
		5.0,
		-1.0,
		6.0,
		1.0,
		0.0,
		0.0
	]);
	const IPIV = new Int32Array( 4 );
	const WORK = new Complex128Array( 4 );
	zsptrf( 'upper', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'upper', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: 4x4_lower_indef (2x2 pivots)', function t() {

	const tc = _4x4_lower_indef;
	const AP = new Complex128Array([
		0.0,
		0.0,
		1.0,
		1.0,
		2.0,
		-1.0,
		3.0,
		0.5,
		0.0,
		0.0,
		4.0,
		2.0,
		5.0,
		-1.0,
		0.0,
		0.0,
		6.0,
		1.0,
		0.0,
		0.0
	]);
	const IPIV = new Int32Array( 4 );
	const WORK = new Complex128Array( 4 );
	zsptrf( 'lower', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'lower', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: singular_lower (INFO > 0)', function t() {

	const tc = singular_lower;
	const AP = new Complex128Array([
		1.0,
		1.0,
		1.0,
		1.0,
		1.0,
		1.0
	]);
	const IPIV = new Int32Array( 2 );
	const WORK = new Complex128Array( 2 );
	zsptrf( 'lower', 2, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'lower', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zsptri: 4x4_upper_swap (pivot interchange)', function t() {

	const tc = _4x4_upper_swap;
	const AP = new Complex128Array([
		0.1,
		0.1,
		0.2,
		0.3,
		5.0,
		1.0,
		10.0,
		1.0,
		0.5,
		-0.5,
		3.0,
		-1.0,
		0.1,
		0.2,
		0.3,
		-0.1,
		0.4,
		0.6,
		4.0,
		2.0
	]);
	const IPIV = new Int32Array( 4 );
	const WORK = new Complex128Array( 4 );
	zsptrf( 'upper', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'upper', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: 4x4_lower_swap (pivot interchange)', function t() {

	const tc = _4x4_lower_swap;
	const AP = new Complex128Array([
		0.1,
		0.1,
		0.2,
		0.3,
		10.0,
		1.0,
		0.1,
		0.2,
		5.0,
		1.0,
		0.5,
		-0.5,
		0.3,
		-0.1,
		3.0,
		-1.0,
		0.4,
		0.6,
		4.0,
		2.0
	]);
	const IPIV = new Int32Array( 4 );
	const WORK = new Complex128Array( 4 );
	zsptrf( 'lower', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'lower', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zsptri: singular_upper (INFO > 0)', function t() {

	const tc = singular_upper;
	const AP = new Complex128Array([
		1.0,
		1.0,
		1.0,
		1.0,
		1.0,
		1.0
	]);
	const IPIV = new Int32Array( 2 );
	const WORK = new Complex128Array( 2 );
	zsptrf( 'upper', 2, AP, 1, 0, IPIV, 1, 0 );
	const info = zsptri( 'upper', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zsptri: ONE / (4, 0) on a 1x1 pivot is (0.25, +0), as in the reference', function t() {
	let info, AP, i;
	const cases = [ [ 'upper', real_n1_upper ], [ 'lower', real_n1_lower ] ];
	for ( i = 0; i < cases.length; i++ ) {
		AP = new Complex128Array( [ 4.0, 0.0 ] );
		info = zsptri( cases[ i ][ 0 ], 1, AP, 1, 0, new Int32Array( [ 0 ] ), 1, 0, new Complex128Array( 1 ), 1, 0 );
		assert.equal( info, cases[ i ][ 1 ].info, cases[ i ][ 0 ] + ':info' );
		assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), cases[ i ][ 1 ].ap, cases[ i ][ 0 ] );
	}
});

test( 'zsptri: a real 2x2 pivot block matches the reference bit for bit, signed zeros included (-AKKP1 / D is the negated quotient)', function t() {
	let info, AP, i;
	const cases = [ [ 'upper', real_2x2_pivot_upper, -1 ], [ 'lower', real_2x2_pivot_lower, -2 ] ];
	for ( i = 0; i < cases.length; i++ ) {
		AP = new Complex128Array( [ 2.0, 0.0, 1.0, 0.0, 3.0, 0.0 ] );
		info = zsptri( cases[ i ][ 0 ], 2, AP, 1, 0, new Int32Array( [ cases[ i ][ 2 ], cases[ i ][ 2 ] ] ), 1, 0, new Complex128Array( 2 ), 1, 0 );
		assert.equal( info, cases[ i ][ 1 ].info, cases[ i ][ 0 ] + ':info' );
		assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), cases[ i ][ 1 ].ap, cases[ i ][ 0 ] );
	}
});

test( 'zsptri: a complex 2x2 pivot block whose T / T is not exactly 1 matches the reference bit for bit (AKKP1 = T / T is computed, not taken as 1)', function t() {
	let info, AP, i;
	const cases = [ [ 'upper', complex_2x2_pivot_upper, -1 ], [ 'lower', complex_2x2_pivot_lower, -2 ] ];
	for ( i = 0; i < cases.length; i++ ) {
		AP = new Complex128Array( [ 0.3, 0.1, -0.8714525376724471, 0.4445995924658721, -0.2, 0.5 ] );
		info = zsptri( cases[ i ][ 0 ], 2, AP, 1, 0, new Int32Array( [ cases[ i ][ 2 ], cases[ i ][ 2 ] ] ), 1, 0, new Complex128Array( 2 ), 1, 0 );
		assert.equal( info, cases[ i ][ 1 ].info, cases[ i ][ 0 ] + ':info' );
		assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), cases[ i ][ 1 ].ap, cases[ i ][ 0 ] );
	}
});
