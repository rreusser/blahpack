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
import dorbdb2 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dorbdb2.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// VARIABLES //

// Match NMAX in test_dorbdb2.f90 — leading dimension of the X11/X21 buffers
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
* @param {boolean} hasTaup1 - whether the fixture has a TAUP1 array
*/
function runFixtureCase( name, M, P, Q, hasPhi, hasTaup1 ) {

	const tc = findCase( name );
	const X11 = buildBuffer( tc.X11in, P, Q );
	const X21 = buildBuffer( tc.X21in, M - P, Q );

	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb2( M, P, Q, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, name + ': info' );
	assertPaddingUntouched( X11, P, Q, name + ': X11 padding' );
	assertPaddingUntouched( X21, M - P, Q, name + ': X21 padding' );

	assertArrayClose( THETA.subarray( 0, Q ), tc.THETA, 1e-12, name + ': THETA' );
	assertArrayClose( TAUP2.subarray( 0, M - P ), tc.TAUP2, 1e-12, name + ': TAUP2' );
	assertArrayClose( TAUQ1.subarray( 0, Q ), tc.TAUQ1, 1e-12, name + ': TAUQ1' );
	assertArrayClose( packMatrix( X11, P, Q ), tc.X11, 1e-11, name + ': X11' );
	assertArrayClose( packMatrix( X21, M - P, Q ), tc.X21, 1e-11, name + ': X21' );

	if ( hasPhi ) {
		assertArrayClose( PHI.subarray( 0, Q - 1 ), tc.PHI, 1e-12, name + ': PHI' );
	}
	if ( hasTaup1 ) {
		assertArrayClose( TAUP1.subarray( 0, P - 1 ), tc.TAUP1, 1e-12, name + ': TAUP1' );
	}
}


// TESTS //

test( 'dorbdb2.strided: m10_p3_q5 (full coverage of both loops + i<P-1 branch)', function t() {
	runFixtureCase( 'm10_p3_q5', 10, 3, 5, true, true );
});

test( 'dorbdb2.strided: m12_p4_q6 (larger case)', function t() {
	runFixtureCase( 'm12_p4_q6', 12, 4, 6, true, true );
});

test( 'dorbdb2.strided: p1_no_taup1 (P=1 — i<P-1 branch never taken)', function t() {
	// P=1: only one iteration of the outer loop, and the inner i<P-1 branch never fires (so TAUP1 unset)
	runFixtureCase( 'p1_no_taup1', 6, 1, 2, true, false );
});

test( 'dorbdb2.strided: p_eq_q (P=Q — second loop runs zero times)', function t() {
	runFixtureCase( 'p_eq_q', 8, 2, 2, true, true );
});

test( 'dorbdb2.strided: p0_only_second_loop (P=0 — first loop never runs; only second loop runs)', function t() {

	const tc = findCase( 'p0_only_second_loop' );
	const X11 = new Float64Array( 1 );
	const X21 = buildBuffer( tc.X21in, 6, 3 );

	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb2( 6, 0, 3, X11, 1, 1, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assertArrayClose( TAUP2.subarray( 0, 3 ), tc.TAUP2, 1e-12, 'p0: TAUP2' );
	assertArrayClose( packMatrix( X21, 6, 3 ), tc.X21, 1e-11, 'p0: X21' );
});

test( 'dorbdb2.strided: q0_quick_return — both loops never execute', function t() {

	const X11 = new Float64Array( 1 );
	const X21 = new Float64Array( LDX_PAD * LDX_PAD );
	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb2( 4, 0, 0, X11, 1, 1, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'dorbdb2.strided: throws RangeError for negative M', function t() {
	const X = new Float64Array( 1 );
	assert.throws( function throws() {
		dorbdb2( -1, 0, 0, X, 1, 1, 0, X, 1, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb2.strided: throws RangeError when P > M-P', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		// M=4, P=3: M-P = 1, P > M-P
		dorbdb2( 4, 3, 1, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb2.strided: throws RangeError when P > Q', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		// M=10, P=4, Q=2: P > Q
		dorbdb2( 10, 4, 2, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb2.strided: throws RangeError when P > M-Q', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		// M=8, P=4, Q=5: M-Q = 3, P > M-Q
		dorbdb2( 8, 4, 5, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb2.strided: throws RangeError when Q < 0', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		dorbdb2( 8, 0, -1, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});


// Regression tests for ticket 0096: the declared minimum WORK used to be `M-Q`, which is smaller than the `max(1,P-1,M-P,Q-1)` elements the reflector applications touch; a WORK of exactly that length silently produced NaN in `X11`.

/**
* Runs `dorbdb2` on a fixed 6-by-3 input (`P = 1`) with a WORK of the given length.
*
* @private
* @param {NonNegativeInteger} lwork - WORK length
* @param {boolean} [poison] - whether to fill WORK with NaN before the call
* @returns {Array} flattened outputs
*/
function runWithWork( lwork, poison ) {
	const M = 6;
	const P = 1;
	const Q = 3;
	let i;

	const X11 = new Float64Array( P * Q );
	const X21 = new Float64Array( ( M - P ) * Q );
	const x11 = X11;
	const x21 = X21;
	for ( i = 0; i < x11.length; i++ ) {
		x11[ i ] = Math.sin( i + 1 );
	}
	for ( i = 0; i < x21.length; i++ ) {
		x21[ i ] = 0.5 * Math.cos( i + 1 );
	}
	const THETA = new Float64Array( Q );
	const PHI = new Float64Array( Q );
	const TAUP1 = new Float64Array( M );
	const TAUP2 = new Float64Array( M );
	const TAUQ1 = new Float64Array( M );
	const WORK = new Float64Array( lwork );
	if ( poison ) {
		WORK.fill( NaN );
	}
	const info = dorbdb2( M, P, Q, X11, 1, P, 0, X21, 1, M - P, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( x11 ), Array.from( x21 ), Array.from( THETA ), Array.from( PHI ), Array.from( TAUP1 ), Array.from( TAUP2 ), Array.from( TAUQ1 ) ];
}

test( 'dorbdb2.strided: a NaN-poisoned WORK of exactly the reference minimum `max(P, M-P+1, Q)` (6) gives the same result as a large WORK (ticket 0016)', function t() {
	const expected = runWithWork( 64 );
	const actual = runWithWork( 6, true );
	assert.deepStrictEqual( actual, expected );
	assert.ok( expected[ 1 ].every( Number.isFinite ), 'X11 is finite' );
});

test( 'dorbdb2.strided: rejects a WORK one below the reference minimum `max(P, M-P+1, Q)` (5) (ticket 0016)', function t() {
	assert.throws( function throws() {
		runWithWork( 5 );
	}, RangeError );
});

test( 'dorbdb2.strided: rejects a WORK of the old minimum `M-Q` (3) when more is needed (ticket 0096)', function t() {
	assert.throws( function throws() {
		runWithWork( 3 );
	}, RangeError );
});
