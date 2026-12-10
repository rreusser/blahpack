/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import { format } from '../../../util.js';
import dlarra from './../lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlarra.jsonl' );
const rawLines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Returns the fixture record by name.
*
* @private
* @param {string} name - case name
* @throws {Error} fixture not found
* @returns {Object} fixture record
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

/**
* Asserts that two numbers are close within a tolerance.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s (rel err %s)', msg, expected, actual, relErr ) );
}

/**
* Checks that the 0-based ISPLIT matches the reference's 1-based split indices.
*
* @private
* @param {Int32Array} ISPLIT - actual split indices (0-based)
* @param {Array} expected - expected split indices, 1-based as the Fortran fixture prints them
* @param {NonNegativeInteger} n - number of splits to check
* @returns {boolean} true if all match
*/
function isplitMatches( ISPLIT, expected, n ) {
	let i;
	if ( ISPLIT.length < n ) {
		return false;
	}
	for ( i = 0; i < n; i++ ) {
		if ( ISPLIT[ i ] !== expected[ i ] - 1 ) {
			return false;
		}
	}
	return true;
}

/**
* Checks each element of e and e2 against expected values.
*
* @private
* @param {Float64Array} e - actual sub-diagonal
* @param {Float64Array} e2 - actual sub-diagonal squares
* @param {Array} expectedE - expected sub-diagonal values
* @param {Array} expectedE2 - expected sub-diagonal squares
* @param {NonNegativeInteger} n - number of entries to check
*/
function checkArrays( e, e2, expectedE, expectedE2, n ) {
	let i;
	for ( i = 0; i < n; i++ ) {
		assertClose( e[ i ], expectedE[ i ], 1e-12, 'e[' + i + ']' );
		assertClose( e2[ i ], expectedE2[ i ], 1e-12, 'e2[' + i + ']' );
	}
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlarra, 'function', 'main export is a function' );
});

test( 'dlarra: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlarra( -1, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 1.0, 1.0, new Int32Array( 1 ), new Int32Array( 0 ), 1, 0 );
	}, RangeError );
});

test( 'dlarra: n_zero (quick return)', function t() {
	const tc = findCase( 'n_zero' );
	const nsplit = new Int32Array( 1 );
	nsplit[ 0 ] = -1;
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 1.0, 1.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
});

test( 'dlarra: n_one', function t() {
	const tc = findCase( 'n_one' );
	const d = new Float64Array( [ 5.0 ] );
	const e = new Float64Array( [ 0.0 ] );
	const e2 = new Float64Array( [ 0.0 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 1, d, 1, 0, e, 1, 0, e2, 1, 0, 1.0, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
});

test( 'dlarra: spltol_neg_no_split', function t() {
	const tc = findCase( 'spltol_neg_no_split' );
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const e2 = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 4, d, 1, 0, e, 1, 0, e2, 1, 0, -0.1, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 3 );
});

test( 'dlarra: spltol_neg_with_splits', function t() {
	const tc = findCase( 'spltol_neg_with_splits' );
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Float64Array( [ 0.01, 1.0, 0.02 ] );
	const e2 = new Float64Array( [ 0.0001, 1.0, 0.0004 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 4, d, 1, 0, e, 1, 0, e2, 1, 0, -0.1, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 3 );
});

test( 'dlarra: spltol_pos_no_split', function t() {
	const tc = findCase( 'spltol_pos_no_split' );
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Float64Array( [ 2.0, 1.5, 2.5 ] );
	const e2 = new Float64Array( [ 4.0, 2.25, 6.25 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 4, d, 1, 0, e, 1, 0, e2, 1, 0, 0.01, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 3 );
});

test( 'dlarra: spltol_pos_with_splits', function t() {
	const tc = findCase( 'spltol_pos_with_splits' );
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Float64Array( [ 0.001, 1.0, 0.001 ] );
	const e2 = new Float64Array( [ 0.000001, 1.0, 0.000001 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 4, d, 1, 0, e, 1, 0, e2, 1, 0, 0.01, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 3 );
});

test( 'dlarra: all_zero_offdiag', function t() {
	const tc = findCase( 'all_zero_offdiag' );
	const d = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	const e = new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const e2 = new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 5, d, 1, 0, e, 1, 0, e2, 1, 0, -0.1, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
});

test( 'dlarra: larger_6x6_neg_spltol', function t() {
	const tc = findCase( 'larger_6x6_neg_spltol' );
	const d = new Float64Array( [ 10.0, 8.0, 6.0, 4.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 0.001, 5.0, 0.002, 3.0, 0.003 ] );
	const e2 = new Float64Array( [ 0.000001, 25.0, 0.000004, 9.0, 0.000009 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 6 );
	const info = dlarra( 6, d, 1, 0, e, 1, 0, e2, 1, 0, -0.01, 10.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 5 );
});

test( 'dlarra: neg_diag_pos_spltol', function t() {
	const tc = findCase( 'neg_diag_pos_spltol' );
	const d = new Float64Array( [ -4.0, -9.0, -1.0 ] );
	const e = new Float64Array( [ 0.01, 0.01 ] );
	const e2 = new Float64Array( [ 0.0001, 0.0001 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	const info = dlarra( 3, d, 1, 0, e, 1, 0, e2, 1, 0, 0.01, 9.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.ok( isplitMatches( ISPLIT, tc.isplit, tc.nsplit ), 'isplit matches' );
	checkArrays( e, e2, tc.e, tc.e2, 2 );
});

test( 'dlarra: strided arrays exercise non-unit strides', function t() {
	const d = new Float64Array( [ 4.0, 0.0, 3.0, 0.0, 2.0, 0.0, 5.0, 0.0 ] );
	const e = new Float64Array( [ 0.001, 0.0, 1.0, 0.0, 0.001, 0.0 ] );
	const e2 = new Float64Array( [ 0.000001, 0.0, 1.0, 0.0, 0.000001, 0.0 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 10 );
	const info = dlarra( 4, d, 2, 0, e, 2, 0, e2, 2, 0, 0.01, 5.0, nsplit, ISPLIT, 2, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( nsplit[ 0 ], 3 );
	assert.strictEqual( ISPLIT[ 0 ], 0 );
	assert.strictEqual( ISPLIT[ 2 ], 2 );
	assert.strictEqual( ISPLIT[ 4 ], 3 );
});

test( 'dlarra: ISPLIT is 0-based (reference 1-based values minus one)', function t() {
	const tc = findCase( 'spltol_neg_with_splits' );
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Float64Array( [ 0.01, 1.0, 0.02 ] );
	const e2 = new Float64Array( [ 0.0001, 1.0, 0.0004 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( 5 );
	let i;
	dlarra( 4, d, 1, 0, e, 1, 0, e2, 1, 0, -0.1, 5.0, nsplit, ISPLIT, 1, 0 );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit );
	assert.deepStrictEqual( Array.from( ISPLIT.subarray( 0, tc.nsplit ) ), [ 0, 2, 3 ] );
	for ( i = 0; i < tc.nsplit; i++ ) {
		assert.strictEqual( ISPLIT[ i ], tc.isplit[ i ] - 1, 'ISPLIT[' + i + ']' );
	}
	// The last entry is N-1, the last 0-based row:
	assert.strictEqual( ISPLIT[ tc.nsplit - 1 ], 3 );
});
