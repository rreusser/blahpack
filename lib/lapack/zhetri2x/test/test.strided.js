/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import path from 'node:path';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zhetri2x from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const rawLines = readFileSync( path.join( fixtureDir, 'zhetri2x.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});

// The Fortran test uses NMAX=6 for the leading dimension and prints columns with stride 2*NMAX doubles.
const FIXTURE_LDA = 6;


// FUNCTIONS //

/**
* Finds a fixture by name.
*
* @private
* @param {string} name - test case name
* @throws {Error} fixture not found
* @returns {Object} fixture entry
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
* Converts a Fortran 1-based IPIV array into the JS convention used by `zsyconv`/`zhetri2x`: non-negative `0`-based indices for `1x1` blocks and bitwise-NOT-encoded indices for `2x2` blocks (which happens automatically since Fortran's negative encoding `-p` and JS's `~(p-1) = -p` agree).
*
* @private
* @param {Array<number>} ipivF - Fortran 1-based pivot array
* @returns {Int32Array} JS-convention pivot array
*/
function convertIpiv( ipivF ) {
	let i;
	const out = new Int32Array( ipivF.length );
	for ( i = 0; i < ipivF.length; i++ ) {
		if ( ipivF[ i ] > 0 ) {
			out[ i ] = ipivF[ i ] - 1;
		} else {
			out[ i ] = ipivF[ i ];
		}
	}
	return out;
}

/**
* Builds a Complex128Array from a flat real-interleaved Fortran column-major buffer (LDA=FIXTURE_LDA, complex elements). The returned array is also LDA=FIXTURE_LDA in complex elements so we can pass it directly to zhetri2x with strideA1=1, strideA2=FIXTURE_LDA.
*
* @private
* @param {Array<number>} aReals - real-interleaved buffer of length `2 * FIXTURE_LDA * N`
* @param {NonNegativeInteger} N - matrix order
* @returns {Complex128Array} complex matrix view
*/
function buildA( aReals, N ) {
	let i;
	const arr = new Complex128Array( FIXTURE_LDA * N );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	for ( i = 0; i < aReals.length; i++ ) {
		buf[ i ] = aReals[ i ];
	}
	return arr;
}

/**
* Returns a Float64Array view over a Complex128Array.
*
* @private
* @param {Complex128Array} cmplxArr - complex array
* @returns {Float64Array} interleaved view
*/
function viewBuf( cmplxArr ) {
	return new Float64Array( cmplxArr.buffer, cmplxArr.byteOffset, cmplxArr.length * 2 );
}

/**
* Asserts approximate scalar equality.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) ); // eslint-disable-line max-len
}

/**
* Asserts Hermitian-triangle equality between two flat Fortran column-major buffers (real-interleaved, complex elements with stride FIXTURE_LDA).
*
* @private
* @param {Float64Array} actual - computed buffer
* @param {Array<number>} expected - reference buffer
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertTriangleClose( actual, expected, uplo, N, tol, msg ) {
	let idx, i, j;
	if ( uplo === 'upper' ) {
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i <= j; i++ ) {
				idx = 2 * ( i + ( j * FIXTURE_LDA ) );
				assertClose( actual[ idx ], expected[ idx ], tol, format( '%s.re[%d,%d]', msg, i, j ) ); // eslint-disable-line max-len
				assertClose( actual[ idx + 1 ], expected[ idx + 1 ], tol, format( '%s.im[%d,%d]', msg, i, j ) ); // eslint-disable-line max-len
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			for ( i = j; i < N; i++ ) {
				idx = 2 * ( i + ( j * FIXTURE_LDA ) );
				assertClose( actual[ idx ], expected[ idx ], tol, format( '%s.re[%d,%d]', msg, i, j ) ); // eslint-disable-line max-len
				assertClose( actual[ idx + 1 ], expected[ idx + 1 ], tol, format( '%s.im[%d,%d]', msg, i, j ) ); // eslint-disable-line max-len
			}
		}
	}
}

/**
* Runs a fixture-driven test case.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {PositiveInteger} nb - block size
* @param {string} caseName - fixture name
*/
function runFixture( uplo, N, nb, caseName ) {

	const tc = findCase( caseName );

	const A = buildA( tc.a_factored, N );
	const ipiv = convertIpiv( tc.ipiv );
	const ldwork = N + nb + 1;
	const work = new Complex128Array( ldwork * ( nb + 3 ) );

	const info = zhetri2x( uplo, N, A, 1, FIXTURE_LDA, 0, ipiv, 1, 0, work, 1, 0, nb );

	assert.equal( info, tc.info, caseName + ':info' );
	const buf = viewBuf( A );
	assertTriangleClose( buf, tc.a_inv, uplo, N, 1e-10, caseName );
}


// TESTS //

test( 'zhetri2x: 4x4 upper definite, nb=2 (1x1 pivots only)', function t() {
	runFixture( 'upper', 4, 2, '4x4_upper_def_nb2' );
});

test( 'zhetri2x: 4x4 lower definite, nb=2 (1x1 pivots only)', function t() {
	runFixture( 'lower', 4, 2, '4x4_lower_def_nb2' );
});

test( 'zhetri2x: 4x4 upper indefinite, nb=2 (2x2 pivots)', function t() {
	runFixture( 'upper', 4, 2, '4x4_upper_indef_nb2' );
});

test( 'zhetri2x: 4x4 lower indefinite, nb=2 (2x2 pivots)', function t() {
	runFixture( 'lower', 4, 2, '4x4_lower_indef_nb2' );
});

test( 'zhetri2x: 5x5 lower mixed pivots, nb=2', function t() {
	runFixture( 'lower', 5, 2, '5x5_lower_mixed_nb2' );
});

test( 'zhetri2x: 5x5 upper mixed pivots, nb=3', function t() {
	runFixture( 'upper', 5, 3, '5x5_upper_mixed_nb3' );
});

test( 'zhetri2x: N=1 lower (trivial)', function t() {
	const tc = findCase( 'n_one_lower' );
	const nb = 2;
	const ldwork = 1 + nb + 1;
	const arr = new Complex128Array( FIXTURE_LDA * 1 );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	buf[ 0 ] = 5.0;
	buf[ 1 ] = 0.0;
	const ipiv = new Int32Array( [ 0 ] );
	const work = new Complex128Array( ldwork * ( nb + 3 ) );
	const info = zhetri2x( 'lower', 1, arr, 1, FIXTURE_LDA, 0, ipiv, 1, 0, work, 1, 0, nb );
	assert.equal( info, tc.info, 'info' );
	assertClose( buf[ 0 ], tc.a_inv[ 0 ], 1e-14, 'a_inv.re[0,0]' );
	assertClose( buf[ 1 ], tc.a_inv[ 1 ], 1e-14, 'a_inv.im[0,0]' );
});

test( 'zhetri2x: N=0 quick return', function t() {
	const tc = findCase( 'n_zero' );
	const A = new Complex128Array( 1 );
	const ipiv = new Int32Array( 1 );
	const work = new Complex128Array( 10 );
	const info = zhetri2x( 'lower', 0, A, 1, 1, 0, ipiv, 1, 0, work, 1, 0, 2 );
	assert.equal( info, tc.info, 'info zero on N=0' );
});

test( 'zhetri2x: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zhetri2x( 'bogus', 1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, 2 );
	}, TypeError );
});

test( 'zhetri2x: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zhetri2x( 'upper', -1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, 2 );
	}, RangeError );
});

test( 'zhetri2x: singular D returns positive info', function t() {

	// Construct a 2x2 case where D(1,1) = 0 with a 1x1 pivot encoded.
	const nb = 2;
	const ldwork = 2 + nb + 1;
	const arr = new Complex128Array( 2 * 2 );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );

	// A is 2x2 lower with A(0,0) = 0 and a 1x1 pivot.
	buf[ 0 ] = 0.0; // A(0,0).re
	buf[ 1 ] = 0.0; // A(0,0).im
	buf[ 2 ] = 1.0; // A(1,0).re
	buf[ 3 ] = 0.0; // A(1,0).im
	buf[ 4 ] = 0.0; // A(0,1).re
	buf[ 5 ] = 0.0; // A(0,1).im
	buf[ 6 ] = 2.0; // A(1,1).re
	buf[ 7 ] = 0.0; // A(1,1).im
	const ipiv = new Int32Array( [ 0, 1 ] );
	const work = new Complex128Array( ldwork * ( nb + 3 ) );
	const info = zhetri2x( 'lower', 2, arr, 1, 2, 0, ipiv, 1, 0, work, 1, 0, nb );
	assert.equal( info, 1, 'info > 0 when D(1,1)=0' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zhetri2x: the 2x2 pivot block\'s T = ABS( WORK(K+1,1) ) / ABS( WORK(K-1,1) ) matches the reference bit for bit (complex ABS is hypot)', function t() {
	const nb = 2;
	let tc = findCase( 'complex_modulus_upper' );
	let A = new Complex128Array( [ 2.0, 0.0, 0.0, 0.0, 0.6, 0.7, 1.0, 0.0 ] );
	let info = zhetri2x( 'upper', 2, A, 1, 2, 0, new Int32Array( [ -1, -1 ] ), 1, 0, new Complex128Array( ( 2 + nb + 1 ) * ( nb + 3 ) ), 1, 0, nb );
	assert.equal( info, tc.info, 'info (upper)' );
	assert.deepStrictEqual( Array.from( new Float64Array( A.buffer ) ), tc.a_inv, 'A (upper)' );

	tc = findCase( 'complex_modulus_lower' );
	A = new Complex128Array( [ 2.0, 0.0, 0.6, -0.7, 0.0, 0.0, 1.0, 0.0 ] );
	info = zhetri2x( 'lower', 2, A, 1, 2, 0, new Int32Array( [ -2, -2 ] ), 1, 0, new Complex128Array( ( 2 + nb + 1 ) * ( nb + 3 ) ), 1, 0, nb );
	assert.equal( info, tc.info, 'info (lower)' );
	assert.deepStrictEqual( Array.from( new Float64Array( A.buffer ) ), tc.a_inv, 'A (lower)' );
});
