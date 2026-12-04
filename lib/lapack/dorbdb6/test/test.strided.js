/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dorbdb6 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dorbdb6.jsonl' ), 'utf8' ).trim().split( '\n' );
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
* Builds a column-major Q stored as a flat Float64Array.
*
* @private
* @param {NonNegativeInteger} LD - leading dimension (rows of storage)
* @param {NonNegativeInteger} cols - number of columns
* @param {Array} entries - array of `[row, col, value]` triples (0-based)
* @returns {Float64Array} flat column-major buffer
*/
function buildQ( LD, cols, entries ) {
	let e, i;

	const out = new Float64Array( LD * cols );
	for ( i = 0; i < entries.length; i++ ) {
		e = entries[ i ];
		out[ e[ 0 ] + (e[ 1 ] * LD) ] = e[ 2 ];
	}
	return out;
}

/**
* Compare two arrays element-wise to within a tolerance.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - absolute tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}


// TESTS //

test( 'dorbdb6.strided: basic_4x4_n2', function t() {

	const tc = findCase( 'basic_4x4_n2' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	// Q1, Q2: 8x8 column-major (NMAX=8 in Fortran)
	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );

	const X1 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2 = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: n_zero (quick path — N=0)', function t() {

	const tc = findCase( 'n_zero' );

	const Q1 = new Float64Array( 64 );
	const Q2 = new Float64Array( 64 );
	const X1 = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X2 = new Float64Array( [ 4.0, 5.0, 6.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 3, 3, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: m1_zero (top half empty)', function t() {

	const tc = findCase( 'm1_zero' );

	const Q1 = new Float64Array( 0 );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const X1 = new Float64Array( 0 );
	const X2 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 0, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: m2_zero (bottom half empty)', function t() {

	const tc = findCase( 'm2_zero' );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 0 );
	const X1 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2 = new Float64Array( 0 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 4, 0, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
});

test( 'dorbdb6.strided: x_in_range_truncated_to_zero', function t() {

	const tc = findCase( 'x_in_range_truncated_to_zero' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const X1 = new Float64Array( [ sq2, 2.0 * sq2, 0.0, 0.0 ] );
	const X2 = new Float64Array( [ sq2, 2.0 * sq2, 0.0, 0.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: stride_2 (non-unit increments)', function t() {

	const tc = findCase( 'stride_2' );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 1, 1.0 ] ] );
	const X1 = new Float64Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const X2 = new Float64Array( [ 4.0, 0.0, 5.0, 0.0, 6.0, 0.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 3, 3, 2, X1, 2, 0, X2, 2, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: m1_m2_n_one (all dims = 1)', function t() {

	const tc = findCase( 'm1_m2_n_one' );

	const Q1 = new Float64Array( [ 1.0 ] );
	const Q2 = new Float64Array( [ 0.0 ] );
	const X1 = new Float64Array( [ 3.0 ] );
	const X2 = new Float64Array( [ 4.0 ] );
	const WORK = new Float64Array( 1 );

	const info = dorbdb6( 1, 1, 1, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: reortho_residual_survives', function t() {

	const tc = findCase( 'reortho_residual_survives' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const X1 = new Float64Array( [ sq2, 0.5 * sq2, 0.1, 0.0 ] );
	const X2 = new Float64Array( [ sq2, 0.5 * sq2, 0.0, 0.2 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( X1, tc.X1, 1e-13, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-13, 'X2' );
});

test( 'dorbdb6.strided: norm_new_equals_n_eps_norm (NORM_NEW = N*EPS*NORM exactly truncates to zero; ticket 0136)', function t() {

	const tc = findCase( 'norm_new_equals_n_eps_norm' );

	// Q has columns e_1, e_2 in X1. ||X|| = 2^60 and the exact first projection leaves [0, 0, 2^9], so the new norm equals N*EPS*||X|| = 2 * 2^-52 * 2^60 exactly: the `<=` test truncates X to zero (with `<`, the second projection would keep 2^9).
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );

	const X1 = new Float64Array( [ 2 ** 60, 0.0, 2 ** 9 ] );
	const X2 = new Float64Array( 1 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb6( 3, 1, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X1 ), tc.X1, 'X1' );
	assert.deepStrictEqual( Array.from( X2 ), tc.X2, 'X2' );
});

test( 'dorbdb6.strided: validation — negative m1 throws', function t() {
	assert.throws( function throws() {
		dorbdb6( -1, 1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb6.strided: validation — negative m2 throws', function t() {
	assert.throws( function throws() {
		dorbdb6( 1, -1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb6.strided: validation — negative N throws', function t() {
	assert.throws( function throws() {
		dorbdb6( 1, 1, -1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb6.strided: validation — zero strideX1 throws', function t() {
	assert.throws( function throws() {
		dorbdb6( 1, 1, 1, new Float64Array( 1 ), 0, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb6.strided: validation — zero strideX2 throws', function t() {
	assert.throws( function throws() {
		dorbdb6( 1, 1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 0, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb6.strided: row-major Q layout produces same projection', function t() {
	let WORK, i, j;

	const Q1cm = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0 ] ); // 4x2 cm
	const Q2cm = new Float64Array( 8 );
	const Q1rm = new Float64Array( 4 * 2 );
	const Q2rm = new Float64Array( 4 * 2 );
	for ( i = 0; i < 4; i++ ) {
		for ( j = 0; j < 2; j++ ) {
			Q1rm[ (i * 2) + j ] = Q1cm[ i + (j * 4) ];
			Q2rm[ (i * 2) + j ] = Q2cm[ i + (j * 4) ];
		}
	}

	const X1cm = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2cm = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	const X1rm = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2rm = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	WORK = new Float64Array( 2 );

	dorbdb6( 4, 4, 2, X1cm, 1, 0, X2cm, 1, 0, Q1cm, 1, 4, 0, Q2cm, 1, 4, 0, WORK, 1, 0 );
	WORK = new Float64Array( 2 );
	dorbdb6( 4, 4, 2, X1rm, 1, 0, X2rm, 1, 0, Q1rm, 2, 1, 0, Q2rm, 2, 1, 0, WORK, 1, 0 );

	assertArrayClose( X1cm, X1rm, 1e-13, 'X1 layout-invariance' );
	assertArrayClose( X2cm, X2rm, 1e-13, 'X2 layout-invariance' );
});

test( 'dorbdb6.strided: nonzero offsets are honored', function t() {

	// X = (3; 4) projected against Q = (1; 0); buffers padded with offsets
	const Q1 = new Float64Array( [ 99.0, 1.0 ] );
	const Q2 = new Float64Array( [ 99.0, 0.0 ] );
	const X1 = new Float64Array( [ 99.0, 99.0, 3.0 ] );
	const X2 = new Float64Array( [ 99.0, 4.0 ] );
	const WORK = new Float64Array( [ 99.0, 0.0 ] );

	const info = dorbdb6( 1, 1, 1, X1, 1, 2, X2, 1, 1, Q1, 1, 1, 1, Q2, 1, 1, 1, WORK, 1, 1 );
	assert.strictEqual( info, 0, 'info' );
	assert.ok( Math.abs( X1[ 2 ] - 0.0 ) < 1e-14, 'X1[2]' );
	assert.ok( Math.abs( X2[ 1 ] - 4.0 ) < 1e-14, 'X2[1]' );
	assert.strictEqual( X1[ 0 ], 99.0, 'X1[0] preserved' );
	assert.strictEqual( X1[ 1 ], 99.0, 'X1[1] preserved' );
	assert.strictEqual( X2[ 0 ], 99.0, 'X2[0] preserved' );
});


// Regression test for ticket 0016: `strided.js` used to demand `max(1, N)` elements of WORK; the reference minimum is `N`, so an `N = 0` call with an empty WORK was wrongly rejected.

/**
* Runs `dorbdb6` with `N = 0` and a WORK of the given length.
*
* @private
* @param {NonNegativeInteger} lwork - WORK length
* @returns {Array} outputs
*/
function runEmptyQ( lwork ) {
	const X1 = new Float64Array( [ 0.3, -0.2, 0.5, 0.1 ] );
	const X2 = new Float64Array( [ -0.4, 0.6, 0.2, 0.7 ] );
	const Q1 = new Float64Array( 1 );
	const Q2 = new Float64Array( 1 );
	const WORK = new Float64Array( lwork );
	const info = dorbdb6( 2, 2, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( X1 ), Array.from( X2 ) ];
}

test( 'dorbdb6.strided: accepts an empty WORK when N = 0 (reference minimum `N`) and matches a large WORK (ticket 0016)', function t() {
	const expected = runEmptyQ( 8 );
	const actual = runEmptyQ( 0 );
	assert.deepStrictEqual( actual, expected );
});
