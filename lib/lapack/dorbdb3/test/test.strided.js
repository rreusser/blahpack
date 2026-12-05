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
import dorbdb3 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dorbdb3.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// VARIABLES //

// Match NMAX in test_dorbdb3.f90 — leading dimension of the X11/X21 buffers
const LDX_PAD = 16;

// Finite nonzero value stored in every buffer slot outside the matrix: a reflector applied to one row or column too many changes it
const PAD_SENTINEL = 0.375;


// FUNCTIONS //

/**
* Locates a fixture record by name.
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
* Builds an `LDX_PAD`-by-`Q` column-major buffer holding a packed `P`-by-`Q` matrix.
*
* @private
* @param {Array} packed - column-major flattened input (length `P*Q`)
* @param {NonNegativeInteger} P - number of rows in the source matrix
* @param {NonNegativeInteger} Q - number of columns in the source matrix
* @returns {Float64Array} padded column-major buffer (`LDX_PAD`-by-`Q` with the source in the first `P` rows of each column)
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
* Compares two arrays element-wise to within a tolerance.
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
* Packs the leading `P`-by-`Q` submatrix from a column-major buffer with leading dimension `LDX_PAD` into a contiguous `P*Q` buffer.
*
* @private
* @param {Float64Array} A - source buffer (column-major, `LDX_PAD` rows)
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
* Runs a fixture-driven test case end-to-end.
*
* @private
* @param {string} name - test case name (must match a fixture record)
* @param {NonNegativeInteger} M - total rows
* @param {NonNegativeInteger} P - rows in `X11`
* @param {NonNegativeInteger} Q - columns
* @param {boolean} hasPhi - whether the fixture has a `PHI` array
*/
function runFixtureCase( name, M, P, Q, hasPhi ) {

	const tc = findCase( name );
	const X11 = buildBuffer( tc.X11in, P, Q );
	const X21 = buildBuffer( tc.X21in, M - P, Q );

	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb3( M, P, Q, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, name + ': info' );
	assertPaddingUntouched( X11, P, Q, name + ': X11 padding' );
	assertPaddingUntouched( X21, M - P, Q, name + ': X21 padding' );

	assertArrayClose( THETA.subarray( 0, Q ), tc.THETA, 1e-13, name + ': THETA' );
	assertArrayClose( TAUP1.subarray( 0, P ), tc.TAUP1, 1e-13, name + ': TAUP1' );
	assertArrayClose( TAUP2.subarray( 0, M - P ), tc.TAUP2, 1e-13, name + ': TAUP2' );
	assertArrayClose( TAUQ1.subarray( 0, Q ), tc.TAUQ1, 1e-13, name + ': TAUQ1' );
	assertArrayClose( packMatrix( X11, P, Q ), tc.X11, 1e-12, name + ': X11' );
	assertArrayClose( packMatrix( X21, M - P, Q ), tc.X21, 1e-12, name + ': X21' );

	if ( hasPhi ) {
		assertArrayClose( PHI.subarray( 0, M - P - 1 ), tc.PHI, 1e-13, name + ': PHI' );
	}
}


// TESTS //

test( 'dorbdb3.strided: basic_8x5x4 (both loops, i<M-P PHI branch)', function t() {
	runFixtureCase( 'basic_8x5x4', 8, 5, 4, true );
});

test( 'dorbdb3.strided: m10_p6_q5 (two iterations of second loop)', function t() {
	runFixtureCase( 'm10_p6_q5', 10, 6, 5, true );
});

test( 'dorbdb3.strided: m10_p7_q6 (second loop runs three times; its P1 applications span several rows and columns of X11)', function t() {
	runFixtureCase( 'm10_p7_q6', 10, 7, 6, true );
});

test( 'dorbdb3.strided: q_eq_mmp (Q=M-P, second loop empty)', function t() {
	runFixtureCase( 'q_eq_mmp', 8, 5, 3, true );
});

test( 'dorbdb3.strided: mp_eq_1 (M-P=1 — i<M-P PHI branch never taken)', function t() {
	runFixtureCase( 'mp_eq_1', 4, 3, 2, false );
});

test( 'dorbdb3.strided: q0_quick_return — loop body never executes', function t() {

	const X11 = new Float64Array( LDX_PAD * LDX_PAD );
	const X21 = new Float64Array( LDX_PAD * LDX_PAD );
	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Float64Array( LDX_PAD );
	const TAUP2 = new Float64Array( LDX_PAD );
	const TAUQ1 = new Float64Array( LDX_PAD );
	const WORK = new Float64Array( LDX_PAD * LDX_PAD );

	const info = dorbdb3( 2, 2, 0, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'dorbdb3.strided: throws RangeError for negative M', function t() {
	const X = new Float64Array( 1 );
	assert.throws( function throws() {
		dorbdb3( -1, 0, 0, X, 1, 1, 0, X, 1, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb3.strided: throws RangeError when 2*P < M', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		// 2*P=2 < M=8 violates the dorbdb3 partition (M-P > P)
		dorbdb3( 8, 1, 4, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb3.strided: throws RangeError when Q < M-P', function t() {
	const X = new Float64Array( 16 );
	assert.throws( function throws() {
		// Q=1 < M-P=2 violates the column-count constraint
		dorbdb3( 6, 4, 1, X, 1, 4, 0, X, 1, 4, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'dorbdb3.strided: returns info=0 when called with M=Q=0 (degenerate)', function t() {

	const X11 = new Float64Array( 1 );
	const X21 = new Float64Array( 1 );
	const THETA = new Float64Array( 1 );
	const PHI = new Float64Array( 1 );
	const TAUP1 = new Float64Array( 1 );
	const TAUP2 = new Float64Array( 1 );
	const TAUQ1 = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );

	const info = dorbdb3( 0, 0, 0, X11, 1, 1, 0, X21, 1, 1, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});


// Regression tests for ticket 0096: the declared minimum WORK used to be `M-Q`, which is smaller than the `max(1,P,M-P-1,Q-1)` elements the reflector applications touch; a WORK of exactly that length silently produced NaN in `X11`.

/**
* Runs `dorbdb3` on a fixed 6-by-3 input (`P = 5`) with a WORK of the given length.
*
* @private
* @param {NonNegativeInteger} lwork - WORK length
* @returns {Array} flattened outputs
*/
function runWithWork( lwork ) {
	const M = 6;
	const P = 5;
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
	const info = dorbdb3( M, P, Q, X11, 1, P, 0, X21, 1, M - P, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( x11 ), Array.from( x21 ), Array.from( THETA ), Array.from( PHI ), Array.from( TAUP1 ), Array.from( TAUP2 ), Array.from( TAUQ1 ) ];
}

test( 'dorbdb3.strided: a WORK of exactly the declared minimum (6, the reference LWORKMIN) gives the same result as a large WORK (ticket 0096)', function t() {
	const expected = runWithWork( 64 );
	const actual = runWithWork( 6 );
	assert.deepStrictEqual( actual, expected );
	assert.ok( expected[ 1 ].every( Number.isFinite ), 'X11 is finite' );
});

test( 'dorbdb3.strided: rejects a WORK one short of the reference LWORKMIN max(P, M-P-1, Q-1) + 1 (ticket 0103)', function t() {
	// M = 6, P = 5, Q = 3: LLARF = 5, LWORKMIN = ILARF + LLARF - 1 = 6.
	assert.throws( function throws() {
		runWithWork( 5 );
	}, RangeError );
});

test( 'dorbdb3.strided: rejects a WORK of the old minimum `M-Q` (3) when more is needed (ticket 0096)', function t() {
	assert.throws( function throws() {
		runWithWork( 3 );
	}, RangeError );
});
