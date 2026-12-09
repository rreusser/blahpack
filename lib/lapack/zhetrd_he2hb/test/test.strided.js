/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetrd_he2hb from './../lib/strided.js';
import workspace from './../lib/workspace.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zhetrd_he2hb.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( parseLine );


// FUNCTIONS //

/**
* Parse a JSONL line into an object.
*
* @private
* @param {string} line - JSON-encoded line
* @returns {Object} parsed fixture case
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Find a fixture case by name.
*
* @private
* @param {string} name - fixture name
* @returns {Object} fixture case
*/
function findCase( name ) {
	return fixture.find( function find( tc ) {
		return tc.name === name;
	});
}

/**
* Build a Hermitian test matrix matching the Fortran fixture inputs.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {number} diagBase - additive offset for the real diagonal value
* @param {number} imagScale - off-diagonal imaginary coefficient
* @returns {Complex128Array} N-by-N column-major Hermitian matrix
*/
function buildHermitian( N, diagBase, imagScale ) {
	let idx, i, j;

	const A = new Complex128Array( N * N );
	const ar = reinterpret( A, 0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = (j * N) + i;
			if ( i === j ) {
				ar[ 2 * idx ] = diagBase + i + 1;
				ar[ (2 * idx) + 1 ] = 0.0;
			} else if ( i < j ) {
				ar[ 2 * idx ] = 1.0 / ( j - i + 1 );
				ar[ (2 * idx) + 1 ] = imagScale / ( j - i + 1 );
			} else {
				ar[ 2 * idx ] = 1.0 / ( i - j + 1 );
				ar[ (2 * idx) + 1 ] = -imagScale / ( i - j + 1 );
			}
		}
	}
	return A;
}

/**
* Allocate a WORK buffer large enough for the given N and kd.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} kd - bandwidth
* @returns {Complex128Array} workspace
*/
function allocWork( N, kd ) {
	const nb = ( kd > 32 ) ? kd : 32;
	return new Complex128Array( Math.max( 1, (N * kd) + (N * nb) + (2 * kd * kd) ) );
}

/**
* Asserts that interleaved complex Float64Array slices match their Fortran fixture: bit for bit in the reference-exact
* mode, normwise otherwise.
*
* In the default mode the Householder norms come from dznrm2, which keeps its own summation order (ticket 0133), so
* entries at rounding level differ from the reference. The default mode compares normwise:
* `|actual - expected| <= tol * max_j |expected_j|`, the scale taken over all re/im parts.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array} expected - expected values (from fixture)
* @param {number} tol - tolerance relative to the array's largest entry
* @param {string} msg - error message prefix
*/
function assertClose( actual, expected, tol, msg ) {
	let scale;
	let bound;
	let i;

	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	if ( EXACT ) {
		for ( i = 0; i < expected.length; i++ ) {
			assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
		}
		return;
	}
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		bound = tol * scale;
		if ( !( Math.abs( actual[ i ] - expected[ i ] ) <= bound ) ) {
			assert.fail( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] + ' (delta ' + ( actual[ i ] - expected[ i ] ) + ')' );
		}
	}
}


// TESTS //

test( 'zhetrd_he2hb strided is a function', function t() {
	assert.strictEqual( typeof zhetrd_he2hb, 'function', 'is a function' );
});

test( 'zhetrd_he2hb strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zhetrd_he2hb( 'invalid', 2, 1, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 1 ), 1, 0, null, 1, 0 );
	}, TypeError );
});

test( 'zhetrd_he2hb strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zhetrd_he2hb( 'upper', -1, 1, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 1 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'zhetrd_he2hb strided throws RangeError for negative kd', function t() {
	assert.throws( function throws() {
		zhetrd_he2hb( 'upper', 2, -1, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 1 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'zhetrd_he2hb: upper, N=8, KD=3 (blocked path)', function t() {

	const tc = findCase( 'upper_n8_kd3' );
	const N = 8;
	const kd = 3;
	const A = buildHermitian( N, 20, 0.5 );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N - kd );

	const info = zhetrd_he2hb( 'upper', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( A, 0 ), tc.A, 1e-12, 'A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-12, 'AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-12, 'TAU' );
});

test( 'zhetrd_he2hb: lower, N=8, KD=3 (blocked path)', function t() {

	const tc = findCase( 'lower_n8_kd3' );
	const N = 8;
	const kd = 3;
	const A = buildHermitian( N, 20, 0.5 );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N - kd );

	const info = zhetrd_he2hb( 'lower', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( A, 0 ), tc.A, 1e-12, 'A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-12, 'AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-12, 'TAU' );
});

test( 'zhetrd_he2hb: upper, N=2, KD=1 (quick return)', function t() {

	const tc = findCase( 'upper_n2_kd1_quick' );
	const N = 2;
	const kd = 1;
	const A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 1.0, 1.0, 5.0, 0.0 ] );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( Math.max( 1, N - kd ) );

	const info = zhetrd_he2hb( 'upper', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-14, 'AB' );
});

test( 'zhetrd_he2hb: lower, N=2, KD=1 (quick return)', function t() {

	const tc = findCase( 'lower_n2_kd1_quick' );
	const N = 2;
	const kd = 1;
	const A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 1.0, 1.0, 5.0, 0.0 ] );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( Math.max( 1, N - kd ) );

	const info = zhetrd_he2hb( 'lower', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-14, 'AB' );
});

test( 'zhetrd_he2hb: N <= kd+1 accepts a one-element WORK (LAPACK 3.12.1: LWMIN = 1 there)', function t() {

	const tc = findCase( 'upper_n2_kd1_lwork1' );
	const N = 2;
	const kd = 1;
	const A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 1.0, 1.0, 5.0, 0.0 ] );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( Math.max( 1, N - kd ) );

	const info = zhetrd_he2hb( 'upper', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, new Complex128Array( 1 ), 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 0.0, 'AB' );
	assert.equal( findCase( 'upper_n2_kd1_query' ).lwmin, 1, 'reference LWMIN' );
	assert.equal( workspace( N, kd, null ).WORK.length, 1, 'null WORK allocates LWMIN = 1' );
});

test( 'zhetrd_he2hb: N > kd+1 still demands the ILAENV2STAGE minimum', function t() {

	const N = 3;
	const kd = 1;
	const A = new Complex128Array( N * N );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N );
	const need = ( N * kd ) + ( N * 32 ) + ( 2 * kd * kd );

	assert.equal( workspace( N, kd, null ).WORK.length, need, 'null WORK allocates the minimum' );
	assert.throws( function f() {
		zhetrd_he2hb( 'upper', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, new Complex128Array( need - 1 ), 1, 0 );
	}, RangeError );
});

test( 'zhetrd_he2hb: N=0 quick return', function t() {

	const tc = findCase( 'n_zero' );
	const A = new Complex128Array( 1 );
	const AB = new Complex128Array( 1 );
	const TAU = new Complex128Array( 1 );

	const info = zhetrd_he2hb( 'upper', 0, 1, A, 1, 1, 0, AB, 1, 2, 0, TAU, 1, 0, allocWork( 0, 1 ), 1, 0 );
	assert.equal( info, tc.info, 'info' );
});

test( 'zhetrd_he2hb: upper, N=12, KD=4 (multiple panels)', function t() {

	const tc = findCase( 'upper_n12_kd4' );
	const N = 12;
	const kd = 4;
	const A = buildHermitian( N, 30, 0.3 );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N - kd );

	const info = zhetrd_he2hb( 'upper', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );

	// Tolerance is loosened to 1e-8 because the multi-panel blocked reduction accumulates rounding through many FLOPs per matrix entry; tiny ordering differences in the trailing updates produce ~1e-9 diffs vs. the Fortran reference:
	assertClose( reinterpret( A, 0 ), tc.A, 1e-8, 'A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-8, 'AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-8, 'TAU' );
});

test( 'zhetrd_he2hb: lower, N=12, KD=4 (multiple panels)', function t() {

	const tc = findCase( 'lower_n12_kd4' );
	const N = 12;
	const kd = 4;
	const A = buildHermitian( N, 30, 0.3 );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N - kd );

	const info = zhetrd_he2hb( 'lower', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, allocWork( N, kd ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( A, 0 ), tc.A, 1e-8, 'A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-8, 'AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-8, 'TAU' );
});

test( 'zhetrd_he2hb: lower, N=8, KD=3 with caller-provided WORK', function t() {

	const tc = findCase( 'lower_n8_kd3' );
	const N = 8;
	const kd = 3;
	const nb = ( kd > 32 ) ? kd : 32;
	const A = buildHermitian( N, 20, 0.5 );
	const AB = new Complex128Array( ( kd + 1 ) * N );
	const TAU = new Complex128Array( N - kd );
	const WORK = new Complex128Array( ( N * kd ) + ( N * nb ) + ( 2 * kd * kd ) );

	const info = zhetrd_he2hb( 'lower', N, kd, A, 1, N, 0, AB, 1, kd + 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( reinterpret( A, 0 ), tc.A, 1e-12, 'A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-12, 'AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-12, 'TAU' );
});

test( 'zhetrd_he2hb: the reference\'s minimum WORK (1 when N <= kd+1, LAPACK 3.12.1; else N*kd + N*max(kd,32) + 2*kd*kd) is enforced and suffices NaN-poisoned', function t() {
	let work;
	let TAU;
	let AB;
	let tc;
	let A;

	function quick( uplo, w ) {
		return zhetrd_he2hb( uplo, 2, 1, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 1 ), 1, 0, w, 1, 0 );
	}
	assert.throws( function throws() {
		quick( 'upper', new Complex128Array( 0 ) ); // LWMIN = 1 for N <= kd+1
	}, RangeError );
	assert.throws( function throws() {
		quick( 'lower', null );
	}, RangeError );
	assert.throws( function throws() {
		zhetrd_he2hb( 'lower', 3, 1, new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 6 ), 1, 2, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 100 ), 1, 0 ); // 3*1 + 3*32 + 2 = 101
	}, RangeError );

	tc = findCase( 'lower_n2_kd1_quick' );
	A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 1.0, 1.0, 5.0, 0.0 ] );
	AB = new Complex128Array( 4 );
	work = new Complex128Array( 1 );
	reinterpret( work, 0 ).fill( NaN );
	assert.equal( zhetrd_he2hb( 'lower', 2, 1, A, 1, 2, 0, AB, 1, 2, 0, new Complex128Array( 1 ), 1, 0, work, 1, 0 ), 0, 'quick info' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-14, 'quick AB' );

	tc = findCase( 'upper_n12_kd4' );
	A = buildHermitian( 12, 30, 0.3 );
	AB = new Complex128Array( 5 * 12 );
	TAU = new Complex128Array( 8 );
	work = new Complex128Array( ( 12 * 4 ) + ( 12 * 32 ) + ( 2 * 4 * 4 ) );
	reinterpret( work, 0 ).fill( NaN );
	assert.equal( zhetrd_he2hb( 'upper', 12, 4, A, 1, 12, 0, AB, 1, 5, 0, TAU, 1, 0, work, 1, 0 ), 0, 'blocked info' );
	assertClose( reinterpret( A, 0 ), tc.A, 1e-8, 'blocked A' );
	assertClose( reinterpret( AB, 0 ), tc.AB, 1e-8, 'blocked AB' );
	assertClose( reinterpret( TAU, 0 ), tc.TAU, 1e-8, 'blocked TAU' );
});
