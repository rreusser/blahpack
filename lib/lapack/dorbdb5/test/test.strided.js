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
import dorbdb5 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dorbdb5.jsonl' ), 'utf8' ).trim().split( '\n' );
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

test( 'dorbdb5.strided: basic_4x4_n2', function t() {

	const tc = findCase( 'basic_4x4_n2' );
	const sq2 = 1.0 / Math.sqrt( 2.0 );

	// Q1, Q2: 8x8 column-major (NMAX=8 in Fortran)
	const Q1 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 0, sq2 ], [ 1, 1, sq2 ] ] );

	const X1 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2 = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: n_zero', function t() {

	const tc = findCase( 'n_zero' );

	// N=0 → no Q columns; X is unchanged because the first quick-return branch (norm > N*EPS) is satisfied trivially (norm > 0) and dorbdb6 with N=0 is a no-op.
	const Q1 = new Float64Array( 1 );
	const Q2 = new Float64Array( 1 );

	const X1 = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X2 = new Float64Array( [ 4.0, 5.0, 6.0 ] );
	const WORK = new Float64Array( 1 );

	const info = dorbdb5( 3, 3, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: zero_x_finds_e3_in_x1', function t() {

	const tc = findCase( 'zero_x_finds_e3_in_x1' );

	// Q has columns e_1, e_2 in the X1 partition. X is exactly zero, so the standard-basis search runs: e_1 and e_2 are in range(Q), e_3 is not, so result = e_3 in X1.
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );

	const X1 = new Float64Array( 4 );
	const X2 = new Float64Array( 4 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 4, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: zero_x_finds_e_first_in_x2', function t() {

	const tc = findCase( 'zero_x_finds_e_first_in_x2' );

	// m1=2, m2=3, n=2; Q spans the entire X1 partition, so the X1-loop never finds an orthogonal e_i. The X2 search then picks e_1 of X2 = unit vector at X2[0].
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );

	const X1 = new Float64Array( 2 );
	const X2 = new Float64Array( 3 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 2, 3, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: m1_zero', function t() {

	const tc = findCase( 'm1_zero' );

	// m1=0; everything happens in X2 only.
	const Q1 = new Float64Array( 1 ); // unused (m1=0)
	const Q2 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );

	const X1 = new Float64Array( 0 );
	const X2 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 0, 4, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: m2_zero', function t() {

	const tc = findCase( 'm2_zero' );

	// m2=0; everything happens in X1 only.
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 1 ); // unused (m2=0)

	const X1 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2 = new Float64Array( 0 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 4, 0, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
});

test( 'dorbdb5.strided: the basis search honors strideX1/strideX2 (the reference indexes X1(J) without INCX; DIFFERENCES.md)', function t() {
	const tc = findCase( 'zero_x_finds_e3_in_x1' );
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );
	const X1 = new Float64Array( 8 ).fill( 99.0 );
	const X2 = new Float64Array( 8 ).fill( 99.0 );
	const WORK = new Float64Array( 8 );
	let i;

	// X = 0 at the strided positions, sentinels between them: the search must zero and set only the strided elements, giving the unit-stride result e_3.
	for ( i = 0; i < 4; i++ ) {
		X1[ 2 * i ] = 0.0;
		X2[ 2 * i ] = 0.0;
	}
	const info = dorbdb5( 4, 4, 2, X1, 2, 0, X2, 2, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( X1[ 2 * i ], tc.X1[ i ], 'X1[' + i + ']' );
		assert.strictEqual( X2[ 2 * i ], tc.X2[ i ], 'X2[' + i + ']' );
		assert.strictEqual( X1[ ( 2 * i ) + 1 ], 99.0, 'X1 gap ' + i );
		assert.strictEqual( X2[ ( 2 * i ) + 1 ], 99.0, 'X2 gap ' + i );
	}
});

test( 'dorbdb5.strided: stride_2', function t() {

	const tc = findCase( 'stride_2' );

	// Stride 2 — Q1(:,1)=e_1, Q2(:,2)=e_1; X1 strided=[1, _, 2, _, 3, _], X2=[4, _, 5, _, 6, _].
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ] ] );
	const Q2 = buildQ( 8, 2, [ [ 0, 1, 1.0 ] ] );

	const X1 = new Float64Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const X2 = new Float64Array( [ 4.0, 0.0, 5.0, 0.0, 6.0, 0.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 3, 3, 2, X1, 2, 0, X2, 2, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: m1_m2_n_one', function t() {

	const tc = findCase( 'm1_m2_n_one' );

	const Q1 = buildQ( 8, 1, [ [ 0, 0, 1.0 ] ] );
	const Q2 = new Float64Array( 8 );

	const X1 = new Float64Array( [ 3.0 ] );
	const X2 = new Float64Array( [ 4.0 ] );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 1, 1, 1, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: tiny_x_falls_through_to_basis_search', function t() {

	const tc = findCase( 'tiny_x_falls_through_to_basis_search' );

	// Q has cols e_1, e_2 in X1; X has tiny norm so the first scaled-projection branch is skipped, and the basis search returns e_3 in X1.
	const Q1 = buildQ( 8, 2, [ [ 0, 0, 1.0 ], [ 1, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );

	const X1 = new Float64Array( [ 1e-300, 1e-300, 0.0 ] );
	const X2 = new Float64Array( 3 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 3, 3, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( X1, tc.X1, 1e-14, 'X1' );
	assertArrayClose( X2, tc.X2, 1e-14, 'X2' );
});

test( 'dorbdb5.strided: norm_equals_n_eps (NORM = N*EPS exactly skips the scaled projection; ticket 0136)', function t() {

	const tc = findCase( 'norm_equals_n_eps' );

	// N = 2 and EPS = 2^-52, so ||X|| = 2^-51 sits exactly on the `norm > N*EPS` boundary: the scaled branch is skipped and the basis search returns e_1 (the scaled branch would return -e_1). Q has columns e_2, e_3 in X1.
	const Q1 = buildQ( 8, 2, [ [ 1, 0, 1.0 ], [ 2, 1, 1.0 ] ] );
	const Q2 = new Float64Array( 8 * 2 );

	const X1 = new Float64Array( [ -( 2 ** -51 ), 0.0, 0.0 ] );
	const X2 = new Float64Array( 1 );
	const WORK = new Float64Array( 8 );

	const info = dorbdb5( 3, 1, 2, X1, 1, 0, X2, 1, 0, Q1, 1, 8, 0, Q2, 1, 8, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X1 ), tc.X1, 'X1' );
	assert.deepStrictEqual( Array.from( X2 ), tc.X2, 'X2' );
});

test( 'dorbdb5.strided: returns info=0 for trivial m1=0 m2=0', function t() {

	const X1 = new Float64Array( 1 );
	const X2 = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );

	const info = dorbdb5( 0, 0, 0, X1, 1, 0, X2, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'dorbdb5.strided: nonzero offsets are honored', function t() {

	// X = (3; 4) projected against Q = (1; 0); buffers padded with offsets.
	const Q1 = new Float64Array( [ 99.0, 1.0 ] );
	const Q2 = new Float64Array( [ 99.0, 0.0 ] );
	const X1 = new Float64Array( [ 99.0, 99.0, 3.0 ] );
	const X2 = new Float64Array( [ 99.0, 4.0 ] );
	const WORK = new Float64Array( [ 99.0, 0.0 ] );

	const info = dorbdb5( 1, 1, 1, X1, 1, 2, X2, 1, 1, Q1, 1, 1, 1, Q2, 1, 1, 1, WORK, 1, 1 );
	assert.strictEqual( info, 0, 'info' );

	// dorbdb5 unit-normalizes X then projects onto e_1; (3,4)/5 → (0.6, 0.8); after subtracting the e_1 component (0.6), the residual is (0, 0.8).
	assert.ok( Math.abs( X1[ 2 ] - 0.0 ) < 1e-13, 'X1[2]' );
	assert.ok( Math.abs( X2[ 1 ] - 0.8 ) < 1e-13, 'X2[1]' );
	assert.strictEqual( X1[ 0 ], 99.0, 'X1[0] preserved' );
	assert.strictEqual( X1[ 1 ], 99.0, 'X1[1] preserved' );
	assert.strictEqual( X2[ 0 ], 99.0, 'X2[0] preserved' );
});

test( 'dorbdb5.strided: row-major Q layout produces same projection', function t() {
	let WORK, i, j;

	// 4x2 column-major Q.
	const Q1cm = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0 ] );
	const Q2cm = new Float64Array( 8 );
	const Q1rm = new Float64Array( 4 * 2 );
	const Q2rm = new Float64Array( 4 * 2 );
	for ( i = 0; i < 4; i++ ) {
		for ( j = 0; j < 2; j++ ) {
			Q1rm[ ( i * 2 ) + j ] = Q1cm[ i + ( j * 4 ) ];
			Q2rm[ ( i * 2 ) + j ] = Q2cm[ i + ( j * 4 ) ];
		}
	}

	const X1cm = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2cm = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	const X1rm = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const X2rm = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
	WORK = new Float64Array( 2 );

	dorbdb5( 4, 4, 2, X1cm, 1, 0, X2cm, 1, 0, Q1cm, 1, 4, 0, Q2cm, 1, 4, 0, WORK, 1, 0 );
	WORK = new Float64Array( 2 );
	dorbdb5( 4, 4, 2, X1rm, 1, 0, X2rm, 1, 0, Q1rm, 2, 1, 0, Q2rm, 2, 1, 0, WORK, 1, 0 );

	assertArrayClose( X1cm, X1rm, 1e-13, 'X1 layout-invariance' );
	assertArrayClose( X2cm, X2rm, 1e-13, 'X2 layout-invariance' );
});

test( 'dorbdb5.strided: validation — negative m1 throws', function t() {
	assert.throws( function throws() {
		dorbdb5( -1, 1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb5.strided: validation — negative m2 throws', function t() {
	assert.throws( function throws() {
		dorbdb5( 1, -1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb5.strided: validation — negative N throws', function t() {
	assert.throws( function throws() {
		dorbdb5( 1, 1, -1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb5.strided: validation — zero strideX1 throws', function t() {
	assert.throws( function throws() {
		dorbdb5( 1, 1, 1, new Float64Array( 1 ), 0, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dorbdb5.strided: validation — zero strideX2 throws', function t() {
	assert.throws( function throws() {
		dorbdb5( 1, 1, 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 0, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});


// Regression test for ticket 0016: `strided.js` used to demand `max(1, N)` elements of WORK; the reference minimum is `N`, so an `N = 0` call with an empty WORK was wrongly rejected.

/**
* Runs `dorbdb5` with `N = 0` and a WORK of the given length.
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
	const info = dorbdb5( 2, 2, 0, X1, 1, 0, X2, 1, 0, Q1, 1, 1, 0, Q2, 1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( X1 ), Array.from( X2 ) ];
}

test( 'dorbdb5.strided: accepts an empty WORK when N = 0 (reference minimum `N`) and matches a large WORK (ticket 0016)', function t() {
	const expected = runEmptyQ( 8 );
	const actual = runEmptyQ( 0 );
	assert.deepStrictEqual( actual, expected );
});
