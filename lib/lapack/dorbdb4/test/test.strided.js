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
import dorbdb4 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dorbdb4.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// VARIABLES //

// Match NMAX in test_dorbdb4.f90 — leading dimension of the X11/X21 buffers
const LDX_PAD = 16;

// Finite nonzero value stored in every buffer slot outside the matrix: a reflector applied to one row or column too many changes it
const PAD_SENTINEL = 0.375;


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
* Build an `LDX_PAD`-by-`Q` column-major buffer holding a packed `P`-by-`Q` matrix.
*
* @private
* @param {Array} packed - column-major flattened input (length `P*Q`)
* @param {NonNegativeInteger} P - number of rows in the source matrix
* @param {NonNegativeInteger} Q - number of columns in the source matrix
* @returns {Float64Array} padded column-major buffer (LDX_PAD-by-Q with the source in the first P rows of each column)
*/
function buildBuffer( packed, P, Q ) {
	let i, j;

	const buf = new Float64Array( LDX_PAD * ( Q + 1 ) ).fill( PAD_SENTINEL );
	for ( j = 0; j < Q; j++ ) {
		for ( i = 0; i < P; i++ ) {
			buf[ i + ( j * LDX_PAD ) ] = packed[ i + ( j * P ) ];
		}
	}
	return buf;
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

/**
* Pack the leading P-by-Q submatrix from a column-major buffer with leading dimension LDX_PAD into a contiguous P*Q buffer.
*
* @private
* @param {Float64Array} A - source buffer (column-major, LDX_PAD rows)
* @param {NonNegativeInteger} P - number of rows in the submatrix
* @param {NonNegativeInteger} Q - number of columns in the submatrix
* @returns {Array} packed contiguous values
*/
function packMatrix( A, P, Q ) {
	let idx, i, j;

	const out = [];
	idx = 0;
	for ( j = 0; j < Q; j++ ) {
		for ( i = 0; i < P; i++ ) {
			out[ idx ] = A[ i + ( j * LDX_PAD ) ];
			idx += 1;
		}
	}
	return out;
}

/**
* Assert that every buffer slot outside the leading `P`-by-`Q` matrix (rows `P..LDX_PAD-1` and the extra column `Q`) still holds `PAD_SENTINEL`.
*
* @private
* @param {Float64Array} A - buffer built by `buildBuffer`
* @param {NonNegativeInteger} P - number of rows in the matrix
* @param {NonNegativeInteger} Q - number of columns in the matrix
* @param {string} msg - assertion message
*/
function assertPaddingUntouched( A, P, Q, msg ) {
	let i;

	const view = A;
	for ( i = 0; i < view.length; i++ ) {
		if ( Math.floor( i / 1 ) % LDX_PAD >= P || Math.floor( i / ( 1 * LDX_PAD ) ) >= Q ) {
			assert.strictEqual( view[ i ], PAD_SENTINEL, msg + '[' + i + ']' );
		}
	}
}

/**
* Run a fixture-driven test case end-to-end.
*
* @private
* @param {string} name - test case name (must match a fixture record)
* @param {NonNegativeInteger} M - total rows
* @param {NonNegativeInteger} P - rows in X11
* @param {NonNegativeInteger} Q - columns
* @param {boolean} hasPhi - whether the fixture has a PHI array
* @param {boolean} hasPhantom - whether the fixture has a PHANTOM array (only present when M > Q)
*/
function runFixtureCase( name, M, P, Q, hasPhi, hasPhantom ) {

	const tc = findCase( name );
	const X11 = buildBuffer( tc.X11in, P, Q );
	const X21 = buildBuffer( tc.X21in, M - P, Q );

	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const PHANTOM = new Float64Array( 2 * LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb4( M, P, Q, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, PHANTOM, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, name + ': info' );
	assertPaddingUntouched( X11, P, Q, name + ': X11 padding' );
	assertPaddingUntouched( X21, M - P, Q, name + ': X21 padding' );

	assertArrayClose( THETA.subarray( 0, Q ), tc.THETA, 1e-12, name + ': THETA' );
	assertArrayClose( TAUQ1.subarray( 0, Q ), tc.TAUQ1, 1e-12, name + ': TAUQ1' );
	assertArrayClose( packMatrix( X11, P, Q ), tc.X11, 1e-11, name + ': X11' );
	assertArrayClose( packMatrix( X21, M - P, Q ), tc.X21, 1e-11, name + ': X21' );

	if ( hasPhi ) {
		assertArrayClose( PHI.subarray( 0, Q - 1 ), tc.PHI, 1e-12, name + ': PHI' );
	}
	if ( hasPhantom ) {
		assertArrayClose( TAUP1.subarray( 0, M - Q ), tc.TAUP1, 1e-12, name + ': TAUP1' );
		assertArrayClose( TAUP2.subarray( 0, M - Q ), tc.TAUP2, 1e-12, name + ': TAUP2' );
		assertArrayClose( PHANTOM.subarray( 0, M ), tc.PHANTOM, 1e-12, name + ': PHANTOM' );
	}
}


// TESTS //

test( 'dorbdb4.strided: basic_8x4x6 (all three loops exercised)', function t() {
	runFixtureCase( 'basic_8x4x6', 8, 4, 6, true, true );
});

test( 'dorbdb4.strided: m10_p5_q7 (larger general case)', function t() {
	runFixtureCase( 'm10_p5_q7', 10, 5, 7, true, true );
});

test( 'dorbdb4.strided: p_eq_q_no_third (third cleanup loop empty when P=Q)', function t() {
	runFixtureCase( 'p_eq_q_no_third', 8, 6, 6, true, true );
});

test( 'dorbdb4.strided: p_small_q_large (third cleanup loop wider than second)', function t() {
	runFixtureCase( 'p_small_q_large', 10, 4, 8, true, true );
});

test( 'dorbdb4.strided: m_eq_q_no_phantom (M=Q so phantom outer loop is skipped)', function t() {
	runFixtureCase( 'm_eq_q_no_phantom', 4, 2, 4, true, false );
});

test( 'dorbdb4.strided: throws RangeError for negative M', function t() {
	const X = new Float64Array( 1 );
	assert.throws( function throws() {
		dorbdb4( -1, 0, 0, X, 1, 1, 0, X, 1, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb4.strided: throws RangeError when P < M-Q', function t() {
	const X = new Float64Array( 16 );

	// M=8, Q=4, M-Q=4, P=2 violates P >= M-Q
	assert.throws( function throws() {
		dorbdb4( 8, 2, 4, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb4.strided: throws RangeError when M-Q > Q', function t() {
	const X = new Float64Array( 16 );

	// M=4, Q=1, M-Q=3 > Q=1 violates M-Q <= Q
	assert.throws( function throws() {
		dorbdb4( 4, 2, 1, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb4.strided: throws RangeError when Q > M', function t() {
	const X = new Float64Array( 16 );

	// M=4, P=4, Q=5: Q > M violates Q <= M
	assert.throws( function throws() {
		dorbdb4( 4, 4, 5, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb4.strided: returns info=0 when called with M=Q=0 (degenerate)', function t() {

	const X11 = new Float64Array( 1 );
	const X21 = new Float64Array( 1 );
	const THETA = new Float64Array( 1 );
	const PHI = new Float64Array( 1 );
	const TAUP1 = new Float64Array( 1 );
	const TAUP2 = new Float64Array( 1 );
	const TAUQ1 = new Float64Array( 1 );
	const PHANTOM = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );

	const info = dorbdb4( 0, 0, 0, X11, 1, 1, 0, X21, 1, 1, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, PHANTOM, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});
