/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dtgex2 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
let lines, fixture, i;

lines = readFileSync( path.join( fixtureDir, 'dtgex2.jsonl' ), 'utf8' );
lines = lines.trim().split( '\n' );
fixture = [];
for ( i = 0; i < lines.length; i++ ) {
	fixture.push( JSON.parse( lines[ i ] ) );
}


// FUNCTIONS //

/**
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {(Object|undefined)} test case or undefined
*/
function findCase( name ) {
	let j;
	for ( j = 0; j < fixture.length; j++ ) {
		if ( fixture[ j ].name === name ) {
			return fixture[ j ];
		}
	}
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, j;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( j = 0; j < expected.length; j++ ) {
		relErr = Math.abs( actual[j] - expected[j] );
		relErr /= ( ( expected[j] === 0.0 ) ? 1.0 : Math.abs( expected[j] ) );
		assert.ok( relErr <= tol, msg + '[' + j + ']' );
	}
}

/**
* Extracts a column-major MxM subblock from an NxN array.
*
* @private
* @param {Float64Array} arr - column-major NxN array
* @param {integer} N - leading dimension
* @param {integer} M - subblock size
* @returns {Array} flat column-major MxM values
*/
function extractColMajor( arr, N, M ) {
	const out = [];
	let j, k;
	for ( j = 0; j < M; j++ ) {
		for ( k = 0; k < M; k++ ) {
			out.push( arr[ k + ( j * N ) ] );
		}
	}
	return out;
}


// TESTS //

test( 'dtgex2::strided: swap_1x1_no_qz', function t() {

	const tc = findCase( 'swap_1x1_no_qz' );
	const N = 3;
	const A = new Float64Array([
		1.0, 0.0, 0.0,
		0.5, 2.0, 0.0,
		0.3, 0.4, 3.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0,
		0.2, 1.5, 0.0,
		0.1, 0.3, 2.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-14, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-14, 'B' );
});

test( 'dtgex2::strided: swap_1x1_with_qz', function t() {

	const tc = findCase( 'swap_1x1_with_qz' );
	const N = 3;
	const A = new Float64Array([
		1.0, 0.0, 0.0,
		0.5, 2.0, 0.0,
		0.3, 0.4, 3.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0,
		0.2, 1.5, 0.0,
		0.1, 0.3, 2.0
	]);
	const Q = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const Z = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-14, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-14, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-14, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-14, 'Z' );
});

test( 'dtgex2::strided: swap_1x1_j1_2', function t() {

	const tc = findCase( 'swap_1x1_j1_2' );
	const N = 3;
	const A = new Float64Array([
		4.0, 0.0, 0.0,
		0.3, 1.0, 0.0,
		0.2, 0.6, 5.0
	]);
	const B = new Float64Array([
		2.0, 0.0, 0.0,
		0.1, 3.0, 0.0,
		0.3, 0.5, 1.0
	]);
	const Q = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const Z = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-14, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-14, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-14, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-14, 'Z' );
});

test( 'dtgex2::strided: swap_2x2_1x1 (N1=2, N2=1)', function t() {

	const tc = findCase( 'swap_2x2_1x1' );
	const N = 4;
	const A = new Float64Array([
		1.0, -0.5, 0.0, 0.0,
		0.5, 1.0, 0.0, 0.0,
		0.3, 0.2, 3.0, 0.0,
		0.1, 0.15, 0.4, 4.0
	]);
	const B = new Float64Array([
		2.0, 0.0, 0.0, 0.0,
		0.3, 2.5, 0.0, 0.0,
		0.1, 0.2, 3.0, 0.0,
		0.05, 0.1, 0.3, 1.5
	]);
	const Q = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.0, 1.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0,
		0.0, 0.0, 0.0, 1.0
	]);
	const Z = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.0, 1.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0,
		0.0, 0.0, 0.0, 1.0
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-13, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-13, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-13, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-13, 'Z' );
});

test( 'dtgex2::strided: swap_1x1_2x2 (N1=1, N2=2)', function t() {

	const tc = findCase( 'swap_1x1_2x2' );
	const N = 4;
	const A = new Float64Array([
		5.0, 0.0, 0.0, 0.0,
		0.3, 1.0, -0.5, 0.0,
		0.2, 0.5, 1.0, 0.0,
		0.1, 0.15, 0.2, 4.0
	]);
	const B = new Float64Array([
		2.0, 0.0, 0.0, 0.0,
		0.1, 1.5, 0.0, 0.0,
		0.05, 0.3, 2.5, 0.0,
		0.02, 0.1, 0.2, 3.0
	]);
	const Q = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.0, 1.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0,
		0.0, 0.0, 0.0, 1.0
	]);
	const Z = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.0, 1.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0,
		0.0, 0.0, 0.0, 1.0
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-13, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-13, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-13, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-13, 'Z' );
});

test( 'dtgex2::strided: swap_2x2_2x2 (N1=2, N2=2)', function t() {

	const tc = findCase( 'swap_2x2_2x2' );
	const N = 5;
	const A = new Float64Array([
		2.0, -1.0, 0.0, 0.0, 0.0,
		1.0, 2.0, 0.0, 0.0, 0.0,
		0.3, 0.4, 5.0, -0.8, 0.0,
		0.2, 0.1, 0.8, 5.0, 0.0,
		0.1, 0.05, 0.3, 0.2, 8.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.2, 1.5, 0.0, 0.0, 0.0,
		0.1, 0.3, 2.0, 0.0, 0.0,
		0.05, 0.1, 0.2, 2.5, 0.0,
		0.02, 0.05, 0.1, 0.15, 3.0
	]);
	const Q = new Float64Array([
		1, 0, 0, 0, 0,
		0, 1, 0, 0, 0,
		0, 0, 1, 0, 0,
		0, 0, 0, 1, 0,
		0, 0, 0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0, 0, 0,
		0, 1, 0, 0, 0,
		0, 0, 1, 0, 0,
		0, 0, 0, 1, 0,
		0, 0, 0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-12, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-12, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-12, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-12, 'Z' );
});

test( 'dtgex2::strided: swap_1x1_n5_j2', function t() {

	const tc = findCase( 'swap_1x1_n5_j2' );
	const N = 5;
	const A = new Float64Array([
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.3, 2.0, 0.0, 0.0, 0.0,
		0.2, 0.5, 4.0, 0.0, 0.0,
		0.1, 0.3, 0.6, 5.0, 0.0,
		0.05, 0.1, 0.2, 0.4, 6.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.1, 1.5, 0.0, 0.0, 0.0,
		0.05, 0.2, 2.0, 0.0, 0.0,
		0.02, 0.1, 0.3, 2.5, 0.0,
		0.01, 0.05, 0.1, 0.2, 3.0
	]);
	const Q = new Float64Array([
		1, 0, 0, 0, 0,
		0, 1, 0, 0, 0,
		0, 0, 1, 0, 0,
		0, 0, 0, 1, 0,
		0, 0, 0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0, 0, 0,
		0, 1, 0, 0, 0,
		0, 0, 1, 0, 0,
		0, 0, 0, 1, 0,
		0, 0, 0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-14, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-14, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-14, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-14, 'Z' );
});

test( 'dtgex2::strided: sb > sa branch', function t() {

	const tc = findCase( 'swap_1x1_sb_gt_sa' );
	const N = 3;
	const A = new Float64Array([
		5.0, 0.0, 0.0,
		0.3, 0.1, 0.0,
		0.2, 0.4, 3.0
	]);
	const B = new Float64Array([
		0.1, 0.0, 0.0,
		0.2, 5.0, 0.0,
		0.1, 0.3, 2.0
	]);
	const Q = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const Z = new Float64Array([
		1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-14, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-14, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-14, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-14, 'Z' );
});

test( 'dtgex2::strided: general case with leading part', function t() {
	let k;

	const tc = findCase( 'swap_1x1_2x2_j2' );
	const N = 5;
	const A = new Float64Array([
		10.0, 0.0, 0.0, 0.0, 0.0,
		0.5, 5.0, 0.0, 0.0, 0.0,
		0.3, 0.3, 1.0, -0.5, 0.0,
		0.2, 0.2, 0.5, 1.0, 0.0,
		0.1, 0.15, 0.2, 0.1, 8.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.1, 1.5, 0.0, 0.0, 0.0,
		0.05, 0.2, 2.0, 0.0, 0.0,
		0.02, 0.1, 0.3, 2.5, 0.0,
		0.01, 0.05, 0.1, 0.15, 3.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	for ( k = 0; k < N; k++ ) {
		Q[ k + ( k * N ) ] = 1.0;
		Z[ k + ( k * N ) ] = 1.0;
	}
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1, 1, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-12, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-12, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-12, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-12, 'Z' );
});

test( 'dtgex2::strided: n1 > N returns 0', function t() {

	const A = new Float64Array( 9 );
	const B = new Float64Array( 9 );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, 3, A, 1, 3, 0, B, 1, 3, 0, A, 1, 3, 0, A, 1, 3, 0, 0, 4, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'returns 0 for n1 > N' );
});

test( 'dtgex2::strided: quick return for N <= 1', function t() {

	const A = new Float64Array([ 1.0 ]);
	const B = new Float64Array([ 2.0 ]);
	const WORK = new Float64Array( 10 );
	const info = dtgex2( false, false, 1, A, 1, 1, 0, B, 1, 1, 0, A, 1, 1, 0, A, 1, 1, 0, 0, 1, 1, WORK, 1, 0, 10 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'returns 0 for N=1' );
});

test( 'dtgex2::strided: quick return for n1 = 0', function t() {

	const A = new Float64Array( 9 );
	const B = new Float64Array( 9 );
	const WORK = new Float64Array( 10 );
	const info = dtgex2( false, false, 3, A, 1, 3, 0, B, 1, 3, 0, A, 1, 3, 0, A, 1, 3, 0, 0, 0, 1, WORK, 1, 0, 10 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'returns 0 for n1=0' );
});

test( 'dtgex2::strided: throws RangeError for insufficient workspace', function t() {
	let WORK, A, B;

	A = new Float64Array( 16 );
	B = new Float64Array( 16 );
	WORK = new Float64Array( 1 );

	// Caller owns the workspace under the migrated convention; an under-sized
	// buffer is a loud RangeError from the wrapper (no base-level LWORK query).
	assert.throws( function throws() {
		dtgex2( false, false, 4, A, 1, 4, 0, B, 1, 4, 0, A, 1, 4, 0, A, 1, 4, 0, 0, 2, 2, WORK, 1, 0, 0 ); // eslint-disable-line max-len
	}, RangeError, 'throws when WORK is too small' );
});

test( 'dtgex2::strided: swap_2x2_2x2 returns info=1 when blocks have identical eigenvalues', function t() {

	// Two 2x2 blocks with identical complex eigenvalue pairs (1±i)

	// The swap is ill-conditioned and should return info=1
	const N = 4;
	const A = new Float64Array([
		1.0, -1.0, 0.0, 0.0,
		1.0, 1.0, 0.0, 0.0,
		0.3, 0.2, 1.0, -1.0,
		0.1, 0.15, 1.0, 1.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.1, 1.0, 0.0, 0.0,
		0.05, 0.1, 1.0, 0.0,
		0.02, 0.05, 0.1, 1.0
	]);
	const Q = new Float64Array([
		1, 0, 0, 0,
		0, 1, 0, 0,
		0, 0, 1, 0,
		0, 0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0, 0,
		0, 1, 0, 0,
		0, 0, 1, 0,
		0, 0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for ill-conditioned 2x2+2x2 swap' );
});

test( 'dtgex2::strided: swap_2x2_2x2 returns info=1 (threshold/stability path)', function t() {

	// Distinct eigenvalues (dtgsy2 succeeds) but large B off-diagonals cause

	// The factorization quality to exceed the threshold or fail the strong test
	const N = 4;
	const A = new Float64Array([
		2.0, -1.0, 0.0, 0.0,
		1.0, 2.0, 0.0, 0.0,
		0.3, 0.4, 5.0, -0.8,
		0.2, 0.1, 0.8, 5.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		100.0, 1.0, 0.0, 0.0,
		100.0, 100.0, 2.0, 0.0,
		100.0, 100.0, 100.0, 2.5
	]);
	const Q = new Float64Array([
		1, 0, 0, 0,
		0, 1, 0, 0,
		0, 0, 1, 0,
		0, 0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0, 0,
		0, 1, 0, 0,
		0, 0, 1, 0,
		0, 0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for threshold/stability failure' );
});

test( 'dtgex2::strided: swap_2x2_2x2 returns info=1 without Q/Z update', function t() {

	const N = 4;
	const A = new Float64Array([
		1.0, -1.0, 0.0, 0.0,
		1.0, 1.0, 0.0, 0.0,
		0.3, 0.2, 1.0, -1.0,
		0.1, 0.15, 1.0, 1.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0,
		0.1, 1.0, 0.0, 0.0,
		0.05, 0.1, 1.0, 0.0,
		0.02, 0.05, 0.1, 1.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for ill-conditioned swap without Q/Z' );
});

test( 'dtgex2::strided: swap_2x2_1x1 returns info=1 (dtgsy2 path)', function t() {

	// 2x2 block with eigenvalues 1±1e-15i, 1x1 block with eigenvalue 1

	// Large off-diagonal coupling makes the swap fail at dtgsy2
	const N = 3;
	const A = new Float64Array([
		1.0, -1e-15, 0.0,
		1e-15, 1.0, 0.0,
		5.0, 5.0, 1.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0,
		5.0, 1.0, 0.0,
		5.0, 5.0, 1.0
	]);
	const Q = new Float64Array([
		1, 0, 0,
		0, 1, 0,
		0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0,
		0, 1, 0,
		0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for ill-conditioned 2x2+1x1 swap' );
});

test( 'dtgex2::strided: swap_1x1_2x2 returns info=1 for nearly-identical eigenvalues', function t() {

	// 1x1 block with eigenvalue 1, 2x2 block with eigenvalues 1±1e-15i
	const N = 3;
	const A = new Float64Array([
		1.0, 0.0, 0.0,
		5.0, 1.0, -1e-15,
		5.0, 1e-15, 1.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0,
		5.0, 1.0, 0.0,
		5.0, 5.0, 1.0
	]);
	const Q = new Float64Array([
		1, 0, 0,
		0, 1, 0,
		0, 0, 1
	]);
	const Z = new Float64Array([
		1, 0, 0,
		0, 1, 0,
		0, 0, 1
	]);
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for ill-conditioned 1x1+2x2 swap' );
});

test( 'dtgex2::strided: swap_2x2_2x2 without Q/Z (wantq=false, wantz=false)', function t() {

	const tc = findCase( 'swap_2x2_2x2' );
	const N = 5;
	const A = new Float64Array([
		2.0, -1.0, 0.0, 0.0, 0.0,
		1.0, 2.0, 0.0, 0.0, 0.0,
		0.3, 0.4, 5.0, -0.8, 0.0,
		0.2, 0.1, 0.8, 5.0, 0.0,
		0.1, 0.05, 0.3, 0.2, 8.0
	]);
	const B = new Float64Array([
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.2, 1.5, 0.0, 0.0, 0.0,
		0.1, 0.3, 2.0, 0.0, 0.0,
		0.05, 0.1, 0.2, 2.5, 0.0,
		0.02, 0.05, 0.1, 0.15, 3.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-12, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-12, 'B' );
});

test( 'dtgex2::strided: swap_2x2_1x1 without Q/Z', function t() {

	const tc = findCase( 'swap_2x2_1x1' );
	const N = 4;
	const A = new Float64Array([
		1.0, -0.5, 0.0, 0.0,
		0.5, 1.0, 0.0, 0.0,
		0.3, 0.2, 3.0, 0.0,
		0.1, 0.15, 0.4, 4.0
	]);
	const B = new Float64Array([
		2.0, 0.0, 0.0, 0.0,
		0.3, 2.5, 0.0, 0.0,
		0.1, 0.2, 3.0, 0.0,
		0.05, 0.1, 0.3, 1.5
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-13, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-13, 'B' );
});

test( 'dtgex2::strided: swap_1x1_2x2 without Q/Z', function t() {

	const tc = findCase( 'swap_1x1_2x2' );
	const N = 4;
	const A = new Float64Array([
		5.0, 0.0, 0.0, 0.0,
		0.3, 1.0, -0.5, 0.0,
		0.2, 0.5, 1.0, 0.0,
		0.1, 0.15, 0.2, 4.0
	]);
	const B = new Float64Array([
		2.0, 0.0, 0.0, 0.0,
		0.1, 1.5, 0.0, 0.0,
		0.05, 0.3, 2.5, 0.0,
		0.02, 0.1, 0.2, 3.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 2, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-13, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-13, 'B' );
});

test( 'dtgex2::strided: swap_2x2_2x2 with larger matrix (exercises trailing part)', function t() {
	let k;

	// N=6 with 2x2+2x2 swap at j1=0, so trailing part (columns 4,5) gets updated
	const N = 6;
	const A = new Float64Array([
		2, -1, 0, 0, 0, 0,
		1, 2, 0, 0, 0, 0,
		0.3, 0.4, 5, -0.8, 0, 0,
		0.2, 0.1, 0.8, 5, 0, 0,
		0.1, 0.05, 0.3, 0.2, 8, 0,
		0.05, 0.02, 0.1, 0.1, 0.3, 9
	]);
	const B = new Float64Array([
		1, 0, 0, 0, 0, 0,
		0.2, 1.5, 0, 0, 0, 0,
		0.1, 0.3, 2, 0, 0, 0,
		0.05, 0.1, 0.2, 2.5, 0, 0,
		0.02, 0.05, 0.1, 0.15, 3, 0,
		0.01, 0.02, 0.05, 0.08, 0.1, 3.5
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	for ( k = 0; k < N; k++ ) {
		Q[ k + ( k * N ) ] = 1.0;
		Z[ k + ( k * N ) ] = 1.0;
	}
	const WORK = new Float64Array( 400 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 2, WORK, 1, 0, 400 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dtgex2::strided: swap_1x1 returns info=1 for weak stability failure', function t() {

	// Non-Schur-form input with nonzero subdiagonal triggers weak stability failure

	// In the 1x1+1x1 swap path (the rotation cannot simultaneously triangularize

	// Both A and B subblocks)
	const N = 3;
	const A = new Float64Array([
		1.0, 0.1, 0.0,
		0.3, 0.5, 0.0,
		0.0, 0.0, 3.0
	]);
	const B = new Float64Array([
		1.0, 0.1, 0.0,
		0.2, 1.0, 0.0,
		0.0, 0.0, 1.0
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( false, false, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'returns info=1 for weak stability failure in 1x1 swap' );
});

test( 'dtgex2::strided: swap_2x2_2x2 at j1=1 (exercises leading part)', function t() {
	let k;

	// N=6 with 2x2+2x2 swap at j1=1, so leading part (row 0) and trailing part get updated
	const N = 6;
	const A = new Float64Array([
		8, 0, 0, 0, 0, 0,
		0.3, 2, -1, 0, 0, 0,
		0.2, 1, 2, 0, 0, 0,
		0.1, 0.4, 0.3, 5, -0.8, 0,
		0.05, 0.2, 0.1, 0.8, 5, 0,
		0.02, 0.1, 0.05, 0.3, 0.2, 9
	]);
	const B = new Float64Array([
		3, 0, 0, 0, 0, 0,
		0.1, 1, 0, 0, 0, 0,
		0.05, 0.2, 1.5, 0, 0, 0,
		0.02, 0.1, 0.3, 2, 0, 0,
		0.01, 0.05, 0.1, 0.2, 2.5, 0,
		0.005, 0.02, 0.05, 0.08, 0.1, 3.5
	]);
	const Q = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	for ( k = 0; k < N; k++ ) {
		Q[ k + ( k * N ) ] = 1.0;
		Z[ k + ( k * N ) ] = 1.0;
	}
	const WORK = new Float64Array( 400 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 1, 2, 2, WORK, 1, 0, 400 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dtgex2::strided: throws RangeError for a null workspace on the block-swap path', function t() {
	const A = new Float64Array([ 1.0, -0.5, 0.0, 0.0, 0.5, 1.0, 0.0, 0.0, 0.3, 0.2, 3.0, 0.0, 0.1, 0.15, 0.4, 4.0 ]); // eslint-disable-line max-len
	const B = new Float64Array([ 2.0, 0.0, 0.0, 0.0, 0.3, 2.5, 0.0, 0.0, 0.1, 0.2, 3.0, 0.0, 0.05, 0.1, 0.3, 1.5 ]); // eslint-disable-line max-len
	const Q = new Float64Array( 16 );
	const Z = new Float64Array( 16 );
	assert.throws( function throws() {
		dtgex2( false, false, 4, A, 1, 4, 0, B, 1, 4, 0, Q, 1, 4, 0, Z, 1, 4, 0, 0, 2, 1, null, 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dtgex2::strided: swap_2x2_1x1 with a nonzero WORK offset matches the fixture', function t() {
	const tc = findCase( 'swap_2x2_1x1' );
	const N = 4;
	const A = new Float64Array([ 1.0, -0.5, 0.0, 0.0, 0.5, 1.0, 0.0, 0.0, 0.3, 0.2, 3.0, 0.0, 0.1, 0.15, 0.4, 4.0 ]); // eslint-disable-line max-len
	const B = new Float64Array([ 2.0, 0.0, 0.0, 0.0, 0.3, 2.5, 0.0, 0.0, 0.1, 0.2, 3.0, 0.0, 0.05, 0.1, 0.3, 1.5 ]); // eslint-disable-line max-len
	const Q = new Float64Array([ 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 ]);
	const Z = new Float64Array([ 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 ]);
	const WORK = new Float64Array( 7 + 18 );
	const info = dtgex2( true, true, N, A, 1, N, 0, B, 1, N, 0, Q, 1, N, 0, Z, 1, N, 0, 0, 2, 1, WORK, 1, 7 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( extractColMajor( A, N, N ), tc.A, 1e-13, 'A' );
	assertArrayClose( extractColMajor( B, N, N ), tc.B, 1e-13, 'B' );
	assertArrayClose( extractColMajor( Q, N, N ), tc.Q, 1e-13, 'Q' );
	assertArrayClose( extractColMajor( Z, N, N ), tc.Z, 1e-13, 'Z' );
});

test( 'dtgex2::strided: N = 0 with n1 = n2 = 2 is a quick return that needs no workspace (reference returns before its LWORK check)', function t() {
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const info = dtgex2( true, true, 0, A, 1, 1, 0, B, 1, 1, 0, A, 1, 1, 0, A, 1, 1, 0, 0, 2, 2, new Float64Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dtgex2::strided: N = 1 is a quick return that needs no workspace', function t() {
	const A = new Float64Array([ 1.0 ]);
	const B = new Float64Array([ 2.0 ]);
	const info = dtgex2( false, false, 1, A, 1, 1, 0, B, 1, 1, 0, A, 1, 1, 0, A, 1, 1, 0, 0, 1, 1, new Float64Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( A[ 0 ], 1.0, 'A unchanged' );
});

test( 'dtgex2::strided: a block ending at N (0-based j1 + n1 = N) is a quick return, as the reference J1+N1 > N', function t() {
	const A = new Float64Array([ 1.0, 0.0, 0.0, 0.5, 2.0, 0.0, 0.3, 0.2, 3.0 ]);
	const B = new Float64Array([ 1.0, 0.0, 0.0, 0.1, 1.5, 0.0, 0.2, 0.1, 2.0 ]);
	const A0 = new Float64Array( A );
	const B0 = new Float64Array( B );
	const WORK = new Float64Array( 64 );
	const info = dtgex2( false, false, 3, A, 1, 3, 0, B, 1, 3, 0, A, 1, 3, 0, A, 1, 3, 0, 1, 2, 1, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.deepEqual( A, A0, 'A unchanged' );
	assert.deepEqual( B, B0, 'B unchanged' );
});

test( 'dtgex2::strided: S(2,2) = 0 takes the left rotation from T (SA < SB)', function t() {
	// After the right rotation the first column of S is zero, so only T gives the left rotation; choosing S leaves S(2,1) = -A(1,2) and fails the weak test:
	const tc = findCase( 'swap_1x1_s22_zero' );
	const A = new Float64Array( [ 1.0, 0.0, 4.0, 0.0 ] );
	const B = new Float64Array( [ 1.0, 0.0, 0.5, 2.0 ] );
	const Q = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const Z = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, 2, A, 1, 2, 0, B, 1, 2, 0, Q, 1, 2, 0, Z, 1, 2, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( Array.from( A ), tc.A, 'A' );
	assert.deepEqual( Array.from( B ), tc.B, 'B' );
	assert.deepEqual( Array.from( Q ), tc.Q, 'Q' );
	assert.deepEqual( Array.from( Z ), tc.Z, 'Z' );
});

test( 'dtgex2::strided: T(2,2) = 0 takes the left rotation from S (SB = 0 <= SA)', function t() {
	// After the right rotation the first column of T is zero, so only S gives the left rotation; choosing T leaves T(2,1) = -B(1,2) and fails the weak test:
	const tc = findCase( 'swap_1x1_t22_zero' );
	const A = new Float64Array( [ 1.0, 0.0, 0.5, 2.0 ] );
	const B = new Float64Array( [ 1.0, 0.0, 4.0, 0.0 ] );
	const Q = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const Z = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const WORK = new Float64Array( 200 );
	const info = dtgex2( true, true, 2, A, 1, 2, 0, B, 1, 2, 0, Q, 1, 2, 0, Z, 1, 2, 0, 0, 1, 1, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( Array.from( A ), tc.A, 'A' );
	assert.deepEqual( Array.from( B ), tc.B, 'B' );
	assert.deepEqual( Array.from( Q ), tc.Q, 'Q' );
	assert.deepEqual( Array.from( Z ), tc.Z, 'Z' );
});
