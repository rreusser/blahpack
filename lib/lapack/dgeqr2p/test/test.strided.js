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
import { format } from '../../../util.js';
import dgeqr2p from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dgeqr2p.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( parseLine );


// FUNCTIONS //

/**
* Parses a JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed object
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Finds a fixture entry by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture entry
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
* @throws {Error} length mismatch or element out of tolerance
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, i;
	if ( actual.length !== expected.length ) {
		throw new Error( format( '%s: length mismatch (actual=%d, expected=%d)', msg, actual.length, expected.length ) );
	}
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		if ( !( relErr <= tol ) ) {
			throw new Error( format( '%s[%d]: expected %f, got %f', msg, i, expected[ i ], actual[ i ] ) );
		}
	}
}


// TESTS //

test( 'dgeqr2p: 3x2', function t() {

	const tc = findCase( '3x2' );
	const A = new Float64Array( [ 1, 3, 5, 2, 4, 6 ] );
	const TAU = new Float64Array( 2 );
	const WORK = new Float64Array( 2 );
	const info = dgeqr2p( 3, 2, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( A, tc.A, 1e-13, 'A' );
	assertArrayClose( TAU, tc.TAU, 1e-13, 'TAU' );

	// R diagonal must be non-negative:
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 4 ] >= 0, 'R[1,1] non-negative' );
});

test( 'dgeqr2p: 2x2', function t() {

	const tc = findCase( '2x2' );
	const A = new Float64Array( [ 4, 3, 1, 2 ] );
	const TAU = new Float64Array( 2 );
	const WORK = new Float64Array( 2 );
	const info = dgeqr2p( 2, 2, A, 1, 2, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( A, tc.A, 1e-13, 'A' );
	assertArrayClose( TAU, tc.TAU, 1e-13, 'TAU' );
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 3 ] >= 0, 'R[1,1] non-negative' );
});

test( 'dgeqr2p: n_zero', function t() {

	const tc = findCase( 'n_zero' );
	const A = new Float64Array( 2 );
	const TAU = new Float64Array( 2 );
	const WORK = new Float64Array( 2 );
	const info = dgeqr2p( 2, 0, A, 1, 2, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
});

test( 'dgeqr2p: m_zero', function t() {

	const tc = findCase( 'm_zero' );
	const A = new Float64Array( 2 );
	const TAU = new Float64Array( 2 );
	const WORK = new Float64Array( 2 );
	const info = dgeqr2p( 0, 2, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
});

test( 'dgeqr2p: 4x3', function t() {

	const tc = findCase( '4x3' );
	const A = new Float64Array( [ 2, 1, 3, 1, 1, 4, 2, 3, 3, 2, 5, 1 ] );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 3 );
	const info = dgeqr2p( 4, 3, A, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( A, tc.A, 1e-13, 'A' );
	assertArrayClose( TAU, tc.TAU, 1e-13, 'TAU' );
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 5 ] >= 0, 'R[1,1] non-negative' );
	assert.ok( A[ 10 ] >= 0, 'R[2,2] non-negative' );
});

test( 'dgeqr2p: 3x4', function t() {

	const tc = findCase( '3x4' );
	const A = new Float64Array( [ 1, 5, 9, 2, 6, 1, 3, 7, 2, 4, 8, 3 ] );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 4 );
	const info = dgeqr2p( 3, 4, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( A, tc.A, 1e-13, 'A' );
	assertArrayClose( TAU, tc.TAU, 1e-13, 'TAU' );
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 4 ] >= 0, 'R[1,1] non-negative' );
	assert.ok( A[ 8 ] >= 0, 'R[2,2] non-negative' );
});

test( 'dgeqr2p: 4x3 does not touch storage past the last column', function t() {
	const tc = findCase( '4x3' );
	const buf = new Float64Array( [ 2, 1, 3, 1, 1, 4, 2, 3, 3, 2, 5, 1, 7, 7, 7, 7 ] );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 4 );
	const info = dgeqr2p( 4, 3, buf, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( buf.subarray( 0, 12 ), tc.A, 1e-13, 'A' );
	assertArrayClose( TAU, tc.TAU, 1e-13, 'TAU' );

	// The trailing slots are a fifth column the reflectors must never reach:
	assert.deepStrictEqual( Array.from( buf.subarray( 12 ) ), [ 7, 7, 7, 7 ] );
});
