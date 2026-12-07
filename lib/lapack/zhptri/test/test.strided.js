/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { assertReference, toHex } from '../../../../test/harness/exact.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhptrf from '../../zhptrf/lib/base.js';
import zhptri from './../lib/strided.js';

// VARIABLES //

// FIXTURES //

import n1_upper from './fixtures/n1_upper.json' with { type: 'json' };
import n1_lower from './fixtures/n1_lower.json' with { type: 'json' };
import _3x3_upper from './fixtures/3x3_upper.json' with { type: 'json' };
import _3x3_lower from './fixtures/3x3_lower.json' with { type: 'json' };
import _4x4_upper_indef from './fixtures/4x4_upper_indef.json' with { type: 'json' };
import _4x4_lower_indef from './fixtures/4x4_lower_indef.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import singular_lower from './fixtures/singular_lower.json' with { type: 'json' };
import _4x4_upper_swap from './fixtures/4x4_upper_swap.json' with { type: 'json' };
import _4x4_lower_swap from './fixtures/4x4_lower_swap.json' with { type: 'json' };
import complex_modulus_upper from './fixtures/complex_modulus_upper.json' with { type: 'json' };
import complex_modulus_lower from './fixtures/complex_modulus_lower.json' with { type: 'json' };
import complex_division_upper from './fixtures/complex_division_upper.json' with { type: 'json' };
import complex_division_lower from './fixtures/complex_division_lower.json' with { type: 'json' };
import complex_division_negzero_upper from './fixtures/complex_division_negzero_upper.json' with { type: 'json' };
import complex_division_negzero_lower from './fixtures/complex_division_negzero_lower.json' with { type: 'json' };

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
* Converts an array to a plain array.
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

test( 'zhptri is a function', function t() {
	assert.equal( typeof zhptri, 'function' );
});

test( 'zhptri: n0 (quick return)', function t() {

	const AP = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const WORK = new Complex128Array( 0 );
	const info = zhptri( 'upper', 0, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhptri: n1_upper', function t() {

	const tc = n1_upper;
	const AP = new Complex128Array( [ 4.0, 0.0 ] );
	const IPIV = new Int32Array( 1 );
	const WORK = new Complex128Array( 1 );
	zhptrf( 'upper', 1, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'upper', 1, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: n1_lower', function t() {

	const tc = n1_lower;
	const AP = new Complex128Array( [ 9.0, 0.0 ] );
	const IPIV = new Int32Array( 1 );
	const WORK = new Complex128Array( 1 );
	zhptrf( 'lower', 1, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'lower', 1, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: 3x3_upper', function t() {

	const tc = _3x3_upper;
	const AP = new Complex128Array([
		4.0,
		0.0,
		1.0,
		2.0,
		5.0,
		0.0,
		3.0,
		-1.0,
		2.0,
		1.0,
		7.0,
		0.0
	]);
	const IPIV = new Int32Array( 3 );
	const WORK = new Complex128Array( 3 );
	zhptrf( 'upper', 3, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'upper', 3, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: 3x3_lower', function t() {

	const tc = _3x3_lower;
	const AP = new Complex128Array([
		4.0,
		0.0,
		1.0,
		-2.0,
		3.0,
		1.0,
		5.0,
		0.0,
		2.0,
		-1.0,
		7.0,
		0.0
	]);
	const IPIV = new Int32Array( 3 );
	const WORK = new Complex128Array( 3 );
	zhptrf( 'lower', 3, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'lower', 3, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: 4x4_upper_indef (2x2 pivots)', function t() {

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
	zhptrf( 'upper', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'upper', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: 4x4_lower_indef (2x2 pivots)', function t() {

	const tc = _4x4_lower_indef;
	const AP = new Complex128Array([
		0.0,
		0.0,
		1.0,
		-1.0,
		2.0,
		1.0,
		3.0,
		-0.5,
		0.0,
		0.0,
		4.0,
		-2.0,
		5.0,
		1.0,
		0.0,
		0.0,
		6.0,
		-1.0,
		0.0,
		0.0
	]);
	const IPIV = new Int32Array( 4 );
	const WORK = new Complex128Array( 4 );
	zhptrf( 'lower', 4, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'lower', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: singular_upper (INFO > 0)', function t() {

	const tc = singular_upper;
	const AP = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const IPIV = new Int32Array( 2 );
	const WORK = new Complex128Array( 2 );
	zhptrf( 'upper', 2, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'upper', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zhptri: singular_lower (INFO > 0)', function t() {

	const tc = singular_lower;
	const AP = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const IPIV = new Int32Array( 2 );
	const WORK = new Complex128Array( 2 );
	zhptrf( 'lower', 2, AP, 1, 0, IPIV, 1, 0 );
	const info = zhptri( 'lower', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zhptri: 4x4_upper_swap (forces pivot interchange)', function t() {

	const tc = _4x4_upper_swap;
	const AP = new Complex128Array([ // eslint-disable-line max-len
		4.93366403009790755e+0,
		0.0,
		3.82327484853487928e-2,
		-4.10644333378360205e-2,
		8.75000000000000083e-2,
		0.0,
		2.20706320260555082e-2,
		-2.57978497205837536e-2,
		9.96000000000000085e+0,
		9.94999999999999996e-1,
		2.87000000000000011e+0,
		0.0,
		2.50000000000000014e-2,
		5.00000000000000028e-2,
		7.49999999999999972e-2,
		-2.50000000000000014e-2,
		1.00000000000000006e-1,
		1.49999999999999994e-1,
		4.0,
		0.0
	]);
	const IPIV = new Int32Array( [ 0, -1, -1, 3 ] );
	const WORK = new Complex128Array( 4 );
	const info = zhptri( 'upper', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});

test( 'zhptri: 4x4_lower_swap (forces pivot interchange)', function t() {

	const tc = _4x4_lower_swap;
	const AP = new Complex128Array([ // eslint-disable-line max-len
		1.00000000000000006e-1,
		0.0,
		1.0e+1,
		-1.0,
		3.87288977159880865e-2,
		-4.56802383316782662e-2,
		3.07845084409136098e-2,
		-5.75968222442899760e-2,
		3.0,
		0.0,
		2.23435948361469724e-2,
		-2.73088381330685269e-2,
		1.15193644488579949e-2,
		-1.82720953326713023e-2,
		4.95372393247269116e+0,
		0.0,
		5.28225483120840222e-2,
		2.13294844038168542e-2,
		3.95375551278967219e+0,
		0.0
	]);
	const IPIV = new Int32Array( [ -3, -3, 2, 3 ] );
	const WORK = new Complex128Array( 4 );
	const info = zhptri( 'lower', 4, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
	const APv = reinterpret( AP, 0 );
	assertArrayClose( toArray( APv ), tc.ap, 1e-12, 'ap' );
	assert.equal( info, tc.info );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zhptri: the 2x2 pivot block\'s T = ABS( AP(KCNEXT+K-1) ) / ABS( AP(KCNEXT+1) ) matches the reference bit for bit (complex ABS is hypot)', function t() {
	const work = new Complex128Array( 2 );
	let AP = new Complex128Array( [ 2.0, 0.0, 0.6, 0.7, 1.0, 0.0 ] );
	let info = zhptri( 'upper', 2, AP, 1, 0, new Int32Array( [ -1, -1 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_modulus_upper.info, 'info (upper)' );
	assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), complex_modulus_upper.ap, 'AP (upper)' );

	AP = new Complex128Array( [ 2.0, 0.0, 0.6, -0.7, 1.0, 0.0 ] );
	info = zhptri( 'lower', 2, AP, 1, 0, new Int32Array( [ -2, -2 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_modulus_lower.info, 'info (lower)' );
	assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), complex_modulus_lower.ap, 'AP (lower)' );
});


// COMPLEX DIVISION (ticket 0143) //

test( 'zhptri: the 2x2 pivot block\'s AKKP1 = AP(KCNEXT+K-1) / T and -AKKP1 / D divide by ( T, +0 ) and ( D, +0 ) as the reference does, and -AKKP1 / D is -( AKKP1 / D ) (signed zeros, bit for bit)', function t() {
	const work = new Complex128Array( 2 );
	let AP = new Complex128Array( [ -10.0, 0.0, 1.0, 0.0, -10.0, 0.0 ] );
	let info = zhptri( 'upper', 2, AP, 1, 0, new Int32Array( [ -1, -1 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_division_upper.info, 'info (upper)' );
	assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), complex_division_upper.ap, 'AP (upper)' );

	AP = new Complex128Array( [ -10.0, 0.0, 1.0, -0.0, -10.0, 0.0 ] );
	info = zhptri( 'lower', 2, AP, 1, 0, new Int32Array( [ -2, -2 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_division_lower.info, 'info (lower)' );
	assert.deepStrictEqual( Array.from( reinterpret( AP, 0 ) ), complex_division_lower.ap, 'AP (lower)' );
});

test( 'zhptri: the 2x2 pivot block\'s AKKP1 = AP(KCNEXT+K-1) / T is Smith\'s division by ( T, +0 ): an off-diagonal ( -0, 5 ) gives Re( AKKP1 ) = +0 (bit for bit in the reference-exact mode; the componentwise default gives -0, ticket 0152)', function t() {
	const work = new Complex128Array( 2 );
	let AP = new Complex128Array( [ -3.0, 0.0, -0.0, 5.0, -0.5, 0.0 ] );
	let info = zhptri( 'upper', 2, AP, 1, 0, new Int32Array( [ -1, -1 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_division_negzero_upper.info, 'info (upper)' );
	assertReference( Array.from( reinterpret( AP, 0 ) ), complex_division_negzero_upper.ap.map( toHex ), 'AP (upper)' );

	AP = new Complex128Array( [ -3.0, 0.0, -0.0, -5.0, -0.5, 0.0 ] );
	info = zhptri( 'lower', 2, AP, 1, 0, new Int32Array( [ -2, -2 ] ), 1, 0, work, 1, 0 );
	assert.equal( info, complex_division_negzero_lower.info, 'info (lower)' );
	assertReference( Array.from( reinterpret( AP, 0 ) ), complex_division_negzero_lower.ap.map( toHex ), 'AP (lower)' );
});
