/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsytriRook from './../lib/strided.js';


// FIXTURES //

import fix3x3UpperF from './fixtures/3x3_upper_factored.json' with { type: 'json' };
import fix3x3UpperI from './fixtures/3x3_upper.json' with { type: 'json' };
import fix3x3LowerF from './fixtures/3x3_lower_factored.json' with { type: 'json' };
import fix3x3LowerI from './fixtures/3x3_lower.json' with { type: 'json' };
import fix4x4UpperIndefF from './fixtures/4x4_upper_indef_factored.json' with { type: 'json' };
import fix4x4UpperIndefI from './fixtures/4x4_upper_indef.json' with { type: 'json' };
import fix4x4LowerIndefF from './fixtures/4x4_lower_indef_factored.json' with { type: 'json' };
import fix4x4LowerIndefI from './fixtures/4x4_lower_indef.json' with { type: 'json' };
import fix4x4UpperSwapF from './fixtures/4x4_upper_swap_factored.json' with { type: 'json' };
import fix4x4UpperSwapI from './fixtures/4x4_upper_swap.json' with { type: 'json' };
import fix4x4LowerSwapF from './fixtures/4x4_lower_swap_factored.json' with { type: 'json' };
import fix4x4LowerSwapI from './fixtures/4x4_lower_swap.json' with { type: 'json' };
import fixN1UpperF from './fixtures/n1_upper_factored.json' with { type: 'json' };
import fixN1UpperI from './fixtures/n1_upper.json' with { type: 'json' };
import fixN1LowerF from './fixtures/n1_lower_factored.json' with { type: 'json' };
import fixN1LowerI from './fixtures/n1_lower.json' with { type: 'json' };
import fixReal2x2Upper from './fixtures/real_2x2_pivot_upper.json' with { type: 'json' };
import fixReal2x2Lower from './fixtures/real_2x2_pivot_lower.json' with { type: 'json' };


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
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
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
* Converts Fortran 1-based IPIV to JS 0-based IPIV (with bitwise NOT for negatives).
*
* @private
* @param {Array} ipiv - Fortran 1-based pivot indices
* @returns {Int32Array} 0-based pivot indices
*/
function convertIPIV( ipiv ) {
	let i;
	const out = new Int32Array( ipiv.length );
	for ( i = 0; i < ipiv.length; i++ ) {
		if ( ipiv[ i ] >= 0 ) {
			out[ i ] = ipiv[ i ] - 1;
		} else {
			out[ i ] = ~( ( -ipiv[ i ] ) - 1 );
		}
	}
	return out;
}

/**
* Builds a Complex128Array from flat interleaved real/imag fixture data.
*
* @private
* @param {Array} arr - flat array (length `2*N*N`)
* @param {NonNegativeInteger} N - matrix order
* @returns {Complex128Array} complex matrix
*/
function complexMatFromFixture( arr, N ) {
	let i;
	const out = new Complex128Array( N * N );
	const view = reinterpret( out, 0 );
	for ( i = 0; i < 2 * N * N; i++ ) {
		view[ i ] = arr[ i ];
	}
	return out;
}

/**
* Slices and copies the first `2*N*N` entries of a fixture array.
*
* @private
* @param {Array} arr - source array
* @param {NonNegativeInteger} N - matrix order
* @returns {Array} sliced expected values
*/
function expectedFromFixture( arr, N ) {
	return arr.slice( 0, 2 * N * N );
}

/**
* Runs a fixture-based test.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - matrix order
* @param {Object} fact - factored fixture (input)
* @param {Object} inv - inverse fixture (expected)
*/
function runFixture( uplo, N, fact, inv ) {

	const A = complexMatFromFixture( fact.a, N );
	const ipiv = convertIPIV( fact.ipiv.slice( 0, N ) );
	const expected = expectedFromFixture( inv.a, N );
	const work = new Complex128Array( N );

	// WORK is scratch on entry: poison it so a read of an unwritten slot surfaces as NaN.
	reinterpret( work, 0 ).fill( NaN );
	const info = zsytriRook( uplo, N, A, 1, N, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, inv.info, 'info' );
	const view = reinterpret( A, 0 );
	assertArrayClose( Array.prototype.slice.call( view ), expected, 1e-12, 'A' );
}


// TESTS //

test( 'zsytri_rook: n1_upper', function t() {
	runFixture( 'upper', 1, fixN1UpperF, fixN1UpperI );
});

test( 'zsytri_rook: n1_lower', function t() {
	runFixture( 'lower', 1, fixN1LowerF, fixN1LowerI );
});

test( 'zsytri_rook: 3x3_upper', function t() {
	runFixture( 'upper', 3, fix3x3UpperF, fix3x3UpperI );
});

test( 'zsytri_rook: 3x3_lower', function t() {
	runFixture( 'lower', 3, fix3x3LowerF, fix3x3LowerI );
});

test( 'zsytri_rook: 4x4_upper_indef', function t() {
	runFixture( 'upper', 4, fix4x4UpperIndefF, fix4x4UpperIndefI );
});

test( 'zsytri_rook: 4x4_lower_indef', function t() {
	runFixture( 'lower', 4, fix4x4LowerIndefF, fix4x4LowerIndefI );
});

test( 'zsytri_rook: 4x4_upper_swap', function t() {
	runFixture( 'upper', 4, fix4x4UpperSwapF, fix4x4UpperSwapI );
});

test( 'zsytri_rook: 4x4_lower_swap', function t() {
	runFixture( 'lower', 4, fix4x4LowerSwapF, fix4x4LowerSwapI );
});

test( 'zsytri_rook: n_zero', function t() {

	const A = new Complex128Array( 1 );
	const ipiv = new Int32Array( 1 );
	const work = new Complex128Array( 1 );
	const info = zsytriRook( 'upper', 0, A, 1, 1, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zsytri_rook: singular upper returns positive info', function t() {

	const A = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	const ipiv = new Int32Array( [ 0, 1 ] );
	const work = new Complex128Array( 2 );
	const info = zsytriRook( 'upper', 2, A, 1, 2, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, 2, 'info should be 2' );
});

test( 'zsytri_rook: singular lower returns positive info', function t() {

	const A = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const ipiv = new Int32Array( [ 0, 1 ] );
	const work = new Complex128Array( 2 );
	const info = zsytriRook( 'lower', 2, A, 1, 2, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, 1, 'info should be 1' );
});

test( 'zsytri_rook: N = 0 accepts an empty WORK (the reference declares WORK( N ); W3)', function t() {
	const info = zsytriRook( 'upper', 0, new Complex128Array( 0 ), 1, 1, 0, new Int32Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.throws( function throws() {
		zsytriRook( 'upper', 2, new Complex128Array( 4 ), 1, 2, 0, new Int32Array( [ 1, 2 ] ), 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, /WORK array must have at least 2 elements/ );
});

test( 'zsytri_rook: a real 2x2 pivot block matches the reference bit for bit, signed zeros included (-AKKP1 / D is the negated quotient)', function t() {
	let info, A, i;
	const cases = [
		[ 'upper', fixReal2x2Upper ],
		[ 'lower', fixReal2x2Lower ]
	];
	for ( i = 0; i < cases.length; i++ ) {
		A = new Complex128Array( [ 2.0, 0.0, 1.0, 0.0, 1.0, 0.0, 3.0, 0.0 ] );
		info = zsytriRook( cases[ i ][ 0 ], 2, A, 1, 2, 0, new Int32Array( [ -1, -2 ] ), 1, 0, new Complex128Array( 2 ), 1, 0 );
		assert.equal( info, cases[ i ][ 1 ].info, cases[ i ][ 0 ] + ':info' );
		assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), cases[ i ][ 1 ].a, cases[ i ][ 0 ] );
	}
});
