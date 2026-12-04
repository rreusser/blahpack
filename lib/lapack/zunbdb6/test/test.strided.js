/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zunbdb6 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zunbdb6.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Locate a fixture record by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture record
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Build a column-major complex Q stored as a flat `Complex128Array`.
*
* @private
* @param {NonNegativeInteger} LD - leading dimension (rows of storage, in complex elements)
* @param {NonNegativeInteger} cols - number of columns
* @param {Array} entries - array of `[row, col, re, im]` tuples (0-based)
* @returns {Complex128Array} flat column-major buffer
*/
function buildQ( LD, cols, entries ) {
	let idx, e, i;

	const out = new Complex128Array( LD * cols );
	const view = reinterpret( out, 0 );
	for ( i = 0; i < entries.length; i++ ) {
		e = entries[ i ];
		idx = ( e[ 0 ] + ( e[ 1 ] * LD ) ) * 2;
		view[ idx ] = e[ 2 ];
		view[ idx + 1 ] = e[ 3 ];
	}
	return out;
}

/**
* Compare an interleaved Float64 view of a complex array against an expected Float64 array.
*
* @private
* @param {Float64Array} actual - actual values (interleaved real/imag)
* @param {Array} expected - expected values (interleaved real/imag)
* @param {NonNegativeInteger} N - number of doubles to compare
* @param {number} tol - absolute tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, N, tol, msg ) {
	let i;
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}


// TESTS //

test( 'zunbdb6.strided: basic_4x4_n2', function t() {

	const tc = findCase( 'basic_4x4_n2' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	// Q1, Q2: 8x2 column-major (NMAX=8 in Fortran). All entries real (zero imag part).
	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );

	const X1 = new Complex128Array( [ 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0 ] );
	const X2 = new Complex128Array( [ 5.0, 5.0, 6.0, 6.0, 7.0, 7.0, 8.0, 8.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 8, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 8, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: n_zero (quick path — N=0)', function t() {

	const tc = findCase( 'n_zero' );

	const Q1 = new Complex128Array( 64 );
	const Q2 = new Complex128Array( 64 );
	const X1 = new Complex128Array( [ 1.0, -1.0, 2.0, -2.0, 3.0, -3.0 ] );
	const X2 = new Complex128Array( [ 4.0, -4.0, 5.0, -5.0, 6.0, -6.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 3, 3, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 6, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 6, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: m1_zero (top half empty)', function t() {

	const tc = findCase( 'm1_zero' );

	const Q1 = new Complex128Array( 0 );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, 1.0, 0.0 ], [ 1, 1, 1.0, 0.0 ] ] );
	const X1 = new Complex128Array( 0 );
	const X2 = new Complex128Array( [ 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 0, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X2v, tc.X2, 8, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: m2_zero (bottom half empty)', function t() {

	const tc = findCase( 'm2_zero' );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0, 0.0 ], [ 1, 1, 1.0, 0.0 ] ] );
	const Q2 = new Complex128Array( 0 );
	const X1 = new Complex128Array( [ 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0 ] );
	const X2 = new Complex128Array( 0 );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 4, 0, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 8, 1e-13, 'X1' );
});

test( 'zunbdb6.strided: x_in_range_truncated_to_zero', function t() {

	const tc = findCase( 'x_in_range_truncated_to_zero' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );
	const X1 = new Complex128Array( [ sq2, 0.0, 2.0 * sq2, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	const X2 = new Complex128Array( [ sq2, 0.0, 2.0 * sq2, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 8, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 8, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: stride_2 (non-unit increments)', function t() {

	const tc = findCase( 'stride_2' );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0, 0.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 1, 1.0, 0.0 ] ] );

	// X with complex stride 2: X1[0]=1+1i, X1[2]=2+2i, X1[4]=3+3i (1-relative entries 1,3,5).
	const X1 = new Complex128Array( [ 1.0, 1.0, 0.0, 0.0, 2.0, 2.0, 0.0, 0.0, 3.0, 3.0, 0.0, 0.0 ] );
	const X2 = new Complex128Array( [ 4.0, 4.0, 0.0, 0.0, 5.0, 5.0, 0.0, 0.0, 6.0, 6.0, 0.0, 0.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 3, 3, 2, X1, 2, 0, X2, 2, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 12, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 12, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: m1_m2_n_one (all dims = 1)', function t() {

	const tc = findCase( 'm1_m2_n_one' );

	const Q1 = new Complex128Array( [ 1.0, 0.0 ] );
	const Q2 = new Complex128Array( [ 0.0, 0.0 ] );
	const X1 = new Complex128Array( [ 3.0, 4.0 ] );
	const X2 = new Complex128Array( [ 5.0, 6.0 ] );
	const WORK = new Complex128Array( 1 );

	const info = zunbdb6( 1, 1, 1, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 2, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 2, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: reortho_residual_survives', function t() {

	const tc = findCase( 'reortho_residual_survives' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2, 0.0 ], [ 1, 1, sq2, 0.0 ] ] );
	const X1 = new Complex128Array( [ sq2, 0.0, 0.5 * sq2, 0.0, 0.1, 0.0, 0.0, 0.0 ] );
	const X2 = new Complex128Array( [ sq2, 0.0, 0.5 * sq2, 0.0, 0.0, 0.0, 0.2, 0.0 ] );
	const WORK = new Complex128Array( 8 );

	const info = zunbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 8, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 8, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: complex_q_one_col (genuinely complex Q so Q^H differs from Q^T)', function t() {

	const tc = findCase( 'complex_q_one_col' );

	// Q1 = [(0.5,0.5); (0.5,-0.5)], Q2 = [(0,0); (0,0)] — unit length, single column
	const Q1 = buildQ( 8, 1, [ [ 0, 0, 0.5, 0.5 ], [ 1, 0, 0.5, -0.5 ] ] );
	const Q2 = buildQ( 8, 1, [] );
	const X1 = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const X2 = new Complex128Array( [ 2.0, 1.0, 1.0, -1.0 ] );
	const WORK = new Complex128Array( 1 );

	const info = zunbdb6( 2, 2, 1, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1v, tc.X1, 4, 1e-13, 'X1' );
	assertArrayClose( X2v, tc.X2, 4, 1e-13, 'X2' );
});

test( 'zunbdb6.strided: norm_new_equals_n_eps_norm (NORM_NEW = N*EPS*NORM exactly truncates to zero; ticket 0136)', function t() {

	const tc = findCase( 'norm_new_equals_n_eps_norm' );

	// Q has columns i*e_1 and e_2 in X1. ||X|| = 2^60 and the exact first projection leaves [0, 0, (0,2^9)], so the new norm equals N*EPS*||X|| = 2 * 2^-52 * 2^60 exactly: the `<=` test truncates X to zero (with `<`, the second projection would keep (0,2^9)).
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 0.0, 1.0 ], [ 1, 1, 1.0, 0.0 ] ] );
	const Q2 = buildQ( 8, 2, [] );
	const X1 = new Complex128Array( [ 0.0, 2 ** 60, 0.0, 0.0, 0.0, 2 ** 9 ] );
	const X2 = new Complex128Array( 1 );
	const WORK = new Complex128Array( 2 );

	const info = zunbdb6( 3, 1, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( X1, 0 ) ), tc.X1, 'X1' );
	assert.deepStrictEqual( Array.from( reinterpret( X2, 0 ) ), tc.X2, 'X2' );
});

test( 'zunbdb6.strided: validation — negative m1 throws', function t() {
	assert.throws( function throws() {
		zunbdb6( -1, 1, 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zunbdb6.strided: validation — negative m2 throws', function t() {
	assert.throws( function throws() {
		zunbdb6( 1, -1, 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zunbdb6.strided: validation — negative N throws', function t() {
	assert.throws( function throws() {
		zunbdb6( 1, 1, -1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zunbdb6.strided: validation — zero strideX1 throws', function t() {
	assert.throws( function throws() {
		zunbdb6( 1, 1, 1, new Complex128Array( 1 ), 0, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zunbdb6.strided: validation — zero strideX2 throws', function t() {
	assert.throws( function throws() {
		zunbdb6( 1, 1, 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 0, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zunbdb6.strided: row-major Q layout produces same projection', function t() {
	let srcIdx, dstIdx, WORK, i, j;

	const Q1cm = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] ); // 4x2 cm
	const Q2cm = new Complex128Array( 8 );
	const Q1rm = new Complex128Array( 4 * 2 );
	const Q2rm = new Complex128Array( 4 * 2 );
	const Q1cmv = reinterpret( Q1cm, 0 );
	const Q2cmv = reinterpret( Q2cm, 0 );
	const Q1rmv = reinterpret( Q1rm, 0 );
	const Q2rmv = reinterpret( Q2rm, 0 );
	for ( i = 0; i < 4; i++ ) {
		for ( j = 0; j < 2; j++ ) {
			srcIdx = ( i + ( j * 4 ) ) * 2;
			dstIdx = ( ( i * 2 ) + j ) * 2;
			Q1rmv[ dstIdx ] = Q1cmv[ srcIdx ];
			Q1rmv[ dstIdx + 1 ] = Q1cmv[ srcIdx + 1 ];
			Q2rmv[ dstIdx ] = Q2cmv[ srcIdx ];
			Q2rmv[ dstIdx + 1 ] = Q2cmv[ srcIdx + 1 ];
		}
	}

	const X1cm = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0 ] );
	const X2cm = new Complex128Array( [ 5.0, 0.0, 6.0, 0.0, 7.0, 0.0, 8.0, 0.0 ] );
	const X1rm = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0 ] );
	const X2rm = new Complex128Array( [ 5.0, 0.0, 6.0, 0.0, 7.0, 0.0, 8.0, 0.0 ] );
	WORK = new Complex128Array( 2 );

	zunbdb6( 4, 4, 2, X1cm, 1, 0, X2cm, 1, 0, Q1cm, 1, 4, 0, Q2cm, 1, 4, 0, WORK, 1, 0 );
	WORK = new Complex128Array( 2 );
	zunbdb6( 4, 4, 2, X1rm, 1, 0, X2rm, 1, 0, Q1rm, 2, 1, 0, Q2rm, 2, 1, 0, WORK, 1, 0 );

	const X1cmv = reinterpret( X1cm, 0 );
	const X1rmv = reinterpret( X1rm, 0 );
	const X2cmv = reinterpret( X2cm, 0 );
	const X2rmv = reinterpret( X2rm, 0 );
	assertArrayClose( X1cmv, X1rmv, 8, 1e-13, 'X1 layout-invariance' );
	assertArrayClose( X2cmv, X2rmv, 8, 1e-13, 'X2 layout-invariance' );
});

test( 'zunbdb6.strided: nonzero offsets are honored', function t() {

	// X = ((3,4); (5,6)) projected against Q = ((1,0); (0,0)); buffers padded with offsets. Expected result (same math as m1_m2_n_one): X1 -> (0,0), X2 -> (5,6).
	const Q1 = new Complex128Array( [ 99.0, 99.0, 1.0, 0.0 ] );
	const Q2 = new Complex128Array( [ 99.0, 99.0, 0.0, 0.0 ] );
	const X1 = new Complex128Array( [ 99.0, 99.0, 99.0, 99.0, 3.0, 4.0 ] );
	const X2 = new Complex128Array( [ 99.0, 99.0, 5.0, 6.0 ] );
	const WORK = new Complex128Array( [ 99.0, 99.0, 0.0, 0.0 ] );

	const info = zunbdb6( 1, 1, 1, X1, 1, 2, X2, 1, 1, Q1, 1, 1, 1, Q2, 1, 1, 1, WORK, 1, 1 );
	const X1v = reinterpret( X1, 0 );
	const X2v = reinterpret( X2, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.ok( Math.abs( X1v[ 4 ] - 0.0 ) < 1e-14, 'X1[2].re' );
	assert.ok( Math.abs( X1v[ 5 ] - 0.0 ) < 1e-14, 'X1[2].im' );
	assert.ok( Math.abs( X2v[ 2 ] - 5.0 ) < 1e-14, 'X2[1].re' );
	assert.ok( Math.abs( X2v[ 3 ] - 6.0 ) < 1e-14, 'X2[1].im' );
	assert.strictEqual( X1v[ 0 ], 99.0, 'X1[0] preserved' );
	assert.strictEqual( X2v[ 0 ], 99.0, 'X2[0] preserved' );
});


// Regression test for ticket 0016: `strided.js` used to demand `max(1, N)` elements of WORK; the reference minimum is `N`, so an `N = 0` call with an empty WORK was wrongly rejected.

/**
* Runs `zunbdb6` with `N = 0` and a WORK of the given length.
*
* @private
* @param {NonNegativeInteger} lwork - WORK length
* @returns {Array} outputs
*/
function runEmptyQ( lwork ) {
	const X1 = new Complex128Array( [ 0.3, -0.2, 0.5, 0.1 ] );
	const X2 = new Complex128Array( [ -0.4, 0.6, 0.2, 0.7 ] );
	const Q1 = new Complex128Array( 1 );
	const Q2 = new Complex128Array( 1 );
	const WORK = new Complex128Array( lwork );
	const info = zunbdb6( 2, 2, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( reinterpret( X1, 0 ) ), Array.from( reinterpret( X2, 0 ) ) ];
}

test( 'zunbdb6.strided: accepts an empty WORK when N = 0 (reference minimum `N`) and matches a large WORK (ticket 0016)', function t() {
	const expected = runEmptyQ( 8 );
	const actual = runEmptyQ( 0 );
	assert.deepStrictEqual( actual, expected );
});
