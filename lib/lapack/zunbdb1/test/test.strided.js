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
import zunbdb1 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zunbdb1.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// VARIABLES //

// Match NMAX in test_zunbdb1.f90 — leading dimension of the X11/X21 buffers (in complex elements)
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
* Build an `LDX_PAD`-by-`Q` column-major Complex128Array buffer holding a packed `P`-by-`Q` complex matrix.
*
* @private
* @param {Array} packed - interleaved real/imag input (length `2*P*Q`, column-major)
* @param {NonNegativeInteger} P - number of rows in the source matrix
* @param {NonNegativeInteger} Q - number of columns in the source matrix
* @returns {Complex128Array} padded column-major buffer (LDX_PAD-by-Q with the source in the first P rows of each column)
*/
function buildBuffer( packed, P, Q ) {
	let src, dst, i, j;

	const buf = new Complex128Array( LDX_PAD * ( Q + 1 ) );
	const view = reinterpret( buf, 0 );
	view.fill( PAD_SENTINEL );
	for ( j = 0; j < Q; j++ ) {
		for ( i = 0; i < P; i++ ) {
			src = ( i + ( j * P ) ) * 2;
			dst = ( i + ( j * LDX_PAD ) ) * 2;
			view[ dst ] = packed[ src ];
			view[ dst + 1 ] = packed[ src + 1 ];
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
* Pack the leading P-by-Q submatrix from a column-major Complex128Array buffer with leading dimension LDX_PAD into a contiguous interleaved real/imag buffer of length `2*P*Q`.
*
* @private
* @param {Complex128Array} A - source buffer (column-major, LDX_PAD rows)
* @param {NonNegativeInteger} P - number of rows in the submatrix
* @param {NonNegativeInteger} Q - number of columns in the submatrix
* @returns {Array} packed contiguous interleaved values
*/
function packMatrix( A, P, Q ) {
	let idx, src, i, j;

	const view = reinterpret( A, 0 );
	const out = [];
	idx = 0;
	for ( j = 0; j < Q; j++ ) {
		for ( i = 0; i < P; i++ ) {
			src = ( i + ( j * LDX_PAD ) ) * 2;
			out[ idx ] = view[ src ];
			out[ idx + 1 ] = view[ src + 1 ];
			idx += 2;
		}
	}
	return out;
}

/**
* Pack the leading N entries of a Complex128Array (in complex elements) into a contiguous interleaved real/imag buffer of length `2*N`.
*
* @private
* @param {Complex128Array} a - source array
* @param {NonNegativeInteger} N - number of complex elements to read
* @returns {Array} interleaved real/imag values
*/
function packVec( a, N ) {
	let i;

	const view = reinterpret( a, 0 );
	const out = [];
	for ( i = 0; i < ( 2 * N ); i++ ) {
		out[ i ] = view[ i ];
	}
	return out;
}

/**
* Assert that every buffer slot outside the leading `P`-by-`Q` matrix (rows `P..LDX_PAD-1` and the extra column `Q`) still holds `PAD_SENTINEL`.
*
* @private
* @param {Complex128Array} A - buffer built by `buildBuffer`
* @param {NonNegativeInteger} P - number of rows in the matrix
* @param {NonNegativeInteger} Q - number of columns in the matrix
* @param {string} msg - assertion message
*/
function assertPaddingUntouched( A, P, Q, msg ) {
	let i;

	const view = reinterpret( A, 0 );
	for ( i = 0; i < view.length; i++ ) {
		if ( Math.floor( i / 2 ) % LDX_PAD >= P || Math.floor( i / ( 2 * LDX_PAD ) ) >= Q ) {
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
*/
function runFixtureCase( name, M, P, Q, hasPhi ) {

	const tc = findCase( name );
	const X11 = buildBuffer( tc.X11in, P, Q );
	const X21 = buildBuffer( tc.X21in, M - P, Q );

	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Complex128Array( LDX_PAD );
	const TAUP2 = new Complex128Array( LDX_PAD );
	const TAUQ1 = new Complex128Array( LDX_PAD );
	const WORK = new Complex128Array( LDX_PAD * LDX_PAD );

	const info = zunbdb1( M, P, Q, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, name + ': info' );
	assertPaddingUntouched( X11, P, Q, name + ': X11 padding' );
	assertPaddingUntouched( X21, M - P, Q, name + ': X21 padding' );

	assertArrayClose( THETA.subarray( 0, Q ), tc.THETA, 1e-12, name + ': THETA' );
	assertArrayClose( packVec( TAUP1, P ), tc.TAUP1, 1e-12, name + ': TAUP1' );
	assertArrayClose( packVec( TAUP2, M - P ), tc.TAUP2, 1e-12, name + ': TAUP2' );
	assertArrayClose( packVec( TAUQ1, Q ), tc.TAUQ1, 1e-12, name + ': TAUQ1' );
	assertArrayClose( packMatrix( X11, P, Q ), tc.X11, 1e-11, name + ': X11' );
	assertArrayClose( packMatrix( X21, M - P, Q ), tc.X21, 1e-11, name + ': X21' );

	if ( hasPhi ) {
		assertArrayClose( PHI.subarray( 0, Q - 1 ), tc.PHI, 1e-12, name + ': PHI' );
	}
}


// TESTS //

test( 'zunbdb1.strided: basic_8x4x2 (real-valued complex input)', function t() {
	runFixtureCase( 'basic_8x4x2', 8, 4, 2, true );
});

test( 'zunbdb1.strided: m10_p5_q3 (3 columns, complex input — exercises the Q1 reflector path twice)', function t() {
	runFixtureCase( 'm10_p5_q3', 10, 5, 3, true );
});

test( 'zunbdb1.strided: q1_no_phi (Q=1 — `i < Q-1` branch never taken)', function t() {
	runFixtureCase( 'q1_no_phi', 6, 3, 1, false );
});

test( 'zunbdb1.strided: q0_quick_return — loop body never executes', function t() {

	const X11 = new Complex128Array( LDX_PAD * LDX_PAD );
	const X21 = new Complex128Array( LDX_PAD * LDX_PAD );
	const THETA = new Float64Array( LDX_PAD );
	const PHI = new Float64Array( LDX_PAD );
	const TAUP1 = new Complex128Array( LDX_PAD );
	const TAUP2 = new Complex128Array( LDX_PAD );
	const TAUQ1 = new Complex128Array( LDX_PAD );
	const WORK = new Complex128Array( LDX_PAD * LDX_PAD );

	const info = zunbdb1( 4, 2, 0, X11, 1, LDX_PAD, 0, X21, 1, LDX_PAD, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'zunbdb1.strided: throws RangeError for negative M', function t() {
	const X = new Complex128Array( 1 );
	assert.throws( function throws() {
		zunbdb1( -1, 0, 0, X, 1, 1, 0, X, 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'zunbdb1.strided: throws RangeError when P < Q', function t() {
	const X = new Complex128Array( 16 );
	assert.throws( function throws() {
		zunbdb1( 8, 1, 2, X, 1, 4, 0, X, 1, 4, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'zunbdb1.strided: throws RangeError when Q < 0', function t() {
	const X = new Complex128Array( 16 );
	assert.throws( function throws() {
		zunbdb1( 8, 4, -1, X, 1, 4, 0, X, 1, 4, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, X, 1, 0, X, 1, 0, X, 1, 0, X, 1, 0 );
	}, RangeError );
});

test( 'zunbdb1.strided: returns info=0 when called with M=Q=0 (degenerate)', function t() {

	const X11 = new Complex128Array( 1 );
	const X21 = new Complex128Array( 1 );
	const THETA = new Float64Array( 1 );
	const PHI = new Float64Array( 1 );
	const TAUP1 = new Complex128Array( 1 );
	const TAUP2 = new Complex128Array( 1 );
	const TAUQ1 = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );

	const info = zunbdb1( 0, 0, 0, X11, 1, 1, 0, X21, 1, 1, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});


// Regression test for ticket 0016: `strided.js` used to demand `max(1, M-Q)` elements of WORK, more than the reference minimum `max(P, M-P, Q)`, and rejected valid calls.

/**
* Runs `zunbdb1` on a fixed 6-by-2 input (`P = 3`) with a WORK of the given length, filled with NaN.
*
* @private
* @param {NonNegativeInteger} lwork - WORK length
* @returns {Array} flattened outputs
*/
function runWithPoisonedWork( lwork ) {
	const M = 6;
	const P = 3;
	const Q = 2;
	let i;

	const X11 = new Complex128Array( P * Q );
	const X21 = new Complex128Array( ( M - P ) * Q );
	const x11 = reinterpret( X11, 0 );
	const x21 = reinterpret( X21, 0 );
	for ( i = 0; i < x11.length; i++ ) {
		x11[ i ] = Math.sin( i + 1 );
	}
	for ( i = 0; i < x21.length; i++ ) {
		x21[ i ] = 0.5 * Math.cos( i + 1 );
	}
	const THETA = new Float64Array( Q );
	const PHI = new Float64Array( Q );
	const TAUP1 = new Complex128Array( M );
	const TAUP2 = new Complex128Array( M );
	const TAUQ1 = new Complex128Array( M );
	const WORK = new Complex128Array( lwork );
	reinterpret( WORK, 0 ).fill( NaN );
	const info = zunbdb1( M, P, Q, X11, 1, P, 0, X21, 1, M - P, 0, THETA, 1, 0, PHI, 1, 0, TAUP1, 1, 0, TAUP2, 1, 0, TAUQ1, 1, 0, WORK, 1, 0 );
	return [ info, Array.from( x11 ), Array.from( x21 ), Array.from( THETA ), Array.from( PHI ), Array.from( reinterpret( TAUP1, 0 ) ), Array.from( reinterpret( TAUP2, 0 ) ), Array.from( reinterpret( TAUQ1, 0 ) ) ];
}

test( 'zunbdb1.strided: a NaN-poisoned WORK of exactly the reference minimum `max(P, M-P, Q)` (3) is accepted and matches a large WORK (ticket 0016)', function t() {
	const expected = runWithPoisonedWork( 64 );
	const actual = runWithPoisonedWork( 3 );
	assert.deepStrictEqual( actual, expected );
	assert.ok( expected[ 1 ].every( Number.isFinite ), 'X11 is finite' );
	assert.ok( expected[ 2 ].every( Number.isFinite ), 'X21 is finite' );
});

test( 'zunbdb1.strided: rejects a WORK one below the reference minimum (2) (ticket 0016)', function t() {
	assert.throws( function throws() {
		runWithPoisonedWork( 2 );
	}, RangeError );
});
