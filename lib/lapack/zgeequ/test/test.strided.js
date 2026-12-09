/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zgeequ from './../lib/strided.js';

// FIXTURES //

import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import zero_row from './fixtures/zero_row.json' with { type: 'json' };
import _1x1 from './fixtures/1x1.json' with { type: 'json' };
import poorly_scaled from './fixtures/poorly_scaled.json' with { type: 'json' };
import rect_2x3 from './fixtures/rect_2x3.json' with { type: 'json' };
import nan_entries from './fixtures/nan_entries.json' with { type: 'json' };
import nan_row from './fixtures/nan_row.json' with { type: 'json' };
import nan_col from './fixtures/nan_col.json' with { type: 'json' };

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

test( 'zgeequ: basic_3x3', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = basic_3x3;
	const A = new Complex128Array([
		4,
		1,
		1,
		-1,
		0.5,
		0.2,
		1,
		0.5,
		3,
		2,
		1,
		-0.5,
		0.5,
		0.1,
		1,
		0.3,
		2,
		1
	]);
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( toArray( r ), tc.r, 1e-14, 'r' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: m_zero', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = m_zero;
	const A = new Complex128Array( 1 );
	const r = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const result = zgeequ( 0, 3, A, 1, 1, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: n_zero', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const r = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const result = zgeequ( 3, 0, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: zero_row', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = zero_row;
	const A = new Complex128Array([
		4,
		1,
		0,
		0,
		1,
		0,
		1,
		0.5,
		0,
		0,
		2,
		0,
		0.5,
		0.1,
		0,
		0,
		3,
		0
	]);
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: 1x1', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = _1x1;
	const A = new Complex128Array( [ 5, 3 ] );
	const r = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const result = zgeequ( 1, 1, A, 1, 1, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( toArray( r ), tc.r, 1e-14, 'r' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: poorly_scaled', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = poorly_scaled;
	const A = new Complex128Array([
		1e6,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e-3,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e3,
		0
	]);
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( toArray( r ), tc.r, 1e-14, 'r' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: rect_2x3', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = rect_2x3;
	const A = new Complex128Array([
		2,
		1,
		1,
		-1,
		3,
		0,
		0.5,
		0.5,
		1,
		1,
		4,
		2
	]);
	const r = new Float64Array( 2 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 2, 3, A, 1, 2, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( toArray( r ), tc.r, 1e-14, 'r' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zgeequ: NaN entries are skipped by MAX, so R, C and AMAX hold no NaN', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_entries;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 3, 3, new Complex128Array( [ 2.0, 0.0, NaN, 1.0, 1.0, 0.0, 1.0, 0.0, 4.0, 0.0, NaN, 1.0, NaN, 1.0, 1.0, 0.0, 8.0, 0.0 ] ), 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.deepEqual( Array.from( c ), tc.c, 'c' );
	assert.equal( rowcnd[ 0 ], tc.rowcnd, 'rowcnd' );
	assert.equal( colcnd[ 0 ], tc.colcnd, 'colcnd' );
});

test( 'zgeequ: a row of only NaN gets R = 0, so info is its index', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_row;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 2 );
	const result = zgeequ( 3, 2, new Complex128Array( [ 1.0, 0.0, NaN, 1.0, 2.0, 0.0, 3.0, 0.0, NaN, 1.0, 4.0, 0.0 ] ), 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});

test( 'zgeequ: a column of only NaN gets C = 0, so info is M plus its index', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_col;
	const r = new Float64Array( 2 );
	const c = new Float64Array( 3 );
	const result = zgeequ( 2, 3, new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, NaN, 1.0, NaN, 1.0, 3.0, 0.0, 4.0, 0.0 ] ), 1, 2, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.deepEqual( Array.from( c ), tc.c, 'c' );
	assert.equal( rowcnd[ 0 ], tc.rowcnd, 'rowcnd' );
});
