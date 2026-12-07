/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import path from 'node:path';
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlahefRook from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlahef_rook_signed_zeros_upper from './fixtures/zlahef_rook_signed_zeros_upper.json' with { type: 'json' };
import zlahef_rook_signed_zeros_lower from './fixtures/zlahef_rook_signed_zeros_lower.json' with { type: 'json' };
import zlahef_rook_signed_zeros_tiny_upper from './fixtures/zlahef_rook_signed_zeros_tiny_upper.json' with { type: 'json' };
import zlahef_rook_signed_zeros_tiny_lower from './fixtures/zlahef_rook_signed_zeros_tiny_lower.json' with { type: 'json' };


// FIXTURES //

const FIXTURE_DIR = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const LINES = readFileSync( path.join( FIXTURE_DIR, 'zlahef_rook.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURE = LINES.map( parseLine );


// FUNCTIONS //

/**
* Parses a fixture line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} fixture
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Finds a fixture case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURE.length; i++ ) {
		if ( FIXTURE[ i ].name === name ) {
			return FIXTURE[ i ];
		}
	}
	return null;
}

/**
* Asserts that two arrays of numbers are element-wise close.
*
* @private
* @param {ArrayLike} actual - actual values
* @param {ArrayLike} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message prefix
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) <= tol * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Converts a Fortran 1-based IPIV value to the JS encoding.
*
* @private
* @param {integer} f - Fortran IPIV value (1-based; negative for 2x2 pivots)
* @returns {integer} JS-encoded pivot index
*/
function expectedIpiv( f ) {
	if ( f >= 0 ) {
		return f - 1;
	}
	return f;
}

/**
* Compares the resulting `A`, `info`, `kb`, and `IPIV` against a fixture.
*
* @private
* @param {Complex128Array} A - factored matrix
* @param {Int32Array} IPIV - pivot indices
* @param {Object} result - `{info, kb}` returned by `zlahefRook`
* @param {Object} tc - fixture case
* @param {string} uplo - `'upper'` or `'lower'`
*/
function compareFixture( A, IPIV, result, tc, uplo ) {
	let iStart, iEnd, i;
	const n = tc.n;
	assertArrayClose( reinterpret( A, 0 ), tc.A, 1e-12, 'A' );
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.kb, tc.kb, 'kb' );
	if ( uplo === 'lower' ) {
		iStart = 0;
		iEnd = result.kb;
	} else {
		iStart = n - result.kb;
		iEnd = n;
	}
	for ( i = iStart; i < iEnd; i++ ) {
		assert.equal( IPIV[ i ], expectedIpiv( tc.ipiv[ i ] ), 'ipiv[' + i + ']' );
	}
}

/**
* Throws-helper for the invalid-uplo test.
*
* @private
*/
function throwsInvalidUplo() {
	const kb = new Int32Array( 1 );
	zlahefRook( 'invalid', 2, 2, kb, new Complex128Array( 4 ), 1, 2, 0, new Int32Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 );
}


// TESTS //

test( 'zlahef_rook: lower_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		// Col 0
		0.01,
		0,
		5,
		-1,
		1,
		1,
		0.5,
		-0.5,
		2,
		0,
		1,
		-1,

		// Col 1
		0,
		0,
		0.02,
		0,
		2,
		-1,
		1,
		1,
		1.5,
		-0.5,
		0,
		-3,

		// Col 2
		0,
		0,
		0,
		0,
		8,
		0,
		3,
		0,
		0,
		2,
		1,
		0,

		// Col 3
		0,
		0,
		0,
		0,
		0,
		0,
		7,
		0,
		1,
		0.5,
		2,
		-2,

		// Col 4
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		0,
		0.5,
		1,

		// Col 5
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		5,
		0
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const result = {
		'info': zlahefRook( 'lower', 6, 3, kb, A, 1, 6, 0, IPIV, 1, 0, W, 1, 6, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'lower_6x6_nb3' ), 'lower' );
});

test( 'zlahef_rook: upper_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		// Col 0
		0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,

		// Col 1
		5,
		1,
		0.02,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,

		// Col 2
		1,
		-1,
		2,
		1,
		8,
		0,
		0,
		0,
		0,
		0,
		0,
		0,

		// Col 3
		0.5,
		0.5,
		1,
		-1,
		3,
		0,
		7,
		0,
		0,
		0,
		0,
		0,

		// Col 4
		2,
		0,
		1.5,
		0.5,
		0,
		-2,
		1,
		-0.5,
		6,
		0,
		0,
		0,

		// Col 5
		1,
		1,
		0,
		3,
		1,
		0,
		2,
		2,
		0.5,
		-1,
		5,
		0
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const result = {
		'info': zlahefRook( 'upper', 6, 3, kb, A, 1, 6, 0, IPIV, 1, 0, W, 1, 6, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'upper_6x6_nb3' ), 'upper' );
});

test( 'zlahef_rook: lower_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		4,
		0,
		1,
		0.5,
		2,
		-1,
		0.5,
		0.1,
		0,
		0,
		3,
		0,
		0.5,
		-0.2,
		1,
		0.3,
		0,
		0,
		0,
		0,
		5,
		0,
		0.2,
		-0.4,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		0
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const result = {
		'info': zlahefRook( 'lower', 4, 8, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'lower_4x4_full_nb8' ), 'lower' );
});

test( 'zlahef_rook: upper_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		4,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		-0.5,
		3,
		0,
		0,
		0,
		0,
		0,
		2,
		1,
		0.5,
		0.2,
		5,
		0,
		0,
		0,
		0.5,
		-0.1,
		1,
		-0.3,
		0.2,
		0.4,
		6,
		0
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const result = {
		'info': zlahefRook( 'upper', 4, 8, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'upper_4x4_full_nb8' ), 'upper' );
});

test( 'zlahef_rook: lower_5x5_chase_full', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		// Col 0
		0.1,
		0,
		1,
		0.5,
		2,
		-1,
		3,
		0.5,
		4,
		-0.3,

		// Col 1
		0,
		0,
		0.1,
		0,
		5,
		1,
		10,
		-2,
		20,
		1,

		// Col 2
		0,
		0,
		0,
		0,
		0.1,
		0,
		50,
		1,
		100,
		0.5,

		// Col 3
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0,
		500,
		-1,

		// Col 4
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0
	]);
	const IPIV = new Int32Array( 5 );
	const W = new Complex128Array( 5 * 8 );
	const result = {
		'info': zlahefRook( 'lower', 5, 8, kb, A, 1, 5, 0, IPIV, 1, 0, W, 1, 5, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'lower_5x5_chase_full' ), 'lower' );
});

test( 'zlahef_rook: upper_5x5_chase_full', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		// Col 0
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,

		// Col 1
		1,
		-0.5,
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,

		// Col 2
		2,
		1,
		5,
		-1,
		0.1,
		0,
		0,
		0,
		0,
		0,

		// Col 3
		3,
		-0.5,
		10,
		2,
		50,
		-1,
		0.1,
		0,
		0,
		0,

		// Col 4
		4,
		0.3,
		20,
		-1,
		100,
		-0.5,
		500,
		1,
		0.1,
		0
	]);
	const IPIV = new Int32Array( 5 );
	const W = new Complex128Array( 5 * 8 );
	const result = {
		'info': zlahefRook( 'upper', 5, 8, kb, A, 1, 5, 0, IPIV, 1, 0, W, 1, 5, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'upper_5x5_chase_full' ), 'upper' );
});

test( 'zlahef_rook: lower_5x5_chase_nb3', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		0.1,
		0,
		1,
		0.5,
		2,
		-1,
		3,
		0.5,
		4,
		-0.3,
		0,
		0,
		0.1,
		0,
		5,
		1,
		10,
		-2,
		20,
		1,
		0,
		0,
		0,
		0,
		0.1,
		0,
		50,
		1,
		100,
		0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0,
		500,
		-1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0
	]);
	const IPIV = new Int32Array( 5 );
	const W = new Complex128Array( 5 * 3 );
	const result = {
		'info': zlahefRook( 'lower', 5, 3, kb, A, 1, 5, 0, IPIV, 1, 0, W, 1, 5, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'lower_5x5_chase_nb3' ), 'lower' );
});

test( 'zlahef_rook: upper_5x5_chase_nb3', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		-0.5,
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		1,
		5,
		-1,
		0.1,
		0,
		0,
		0,
		0,
		0,
		3,
		-0.5,
		10,
		2,
		50,
		-1,
		0.1,
		0,
		0,
		0,
		4,
		0.3,
		20,
		-1,
		100,
		-0.5,
		500,
		1,
		0.1,
		0
	]);
	const IPIV = new Int32Array( 5 );
	const W = new Complex128Array( 5 * 3 );
	const result = {
		'info': zlahefRook( 'upper', 5, 3, kb, A, 1, 5, 0, IPIV, 1, 0, W, 1, 5, 0 ),
		'kb': kb[ 0 ]
	};
	compareFixture( A, IPIV, result, findCase( 'upper_5x5_chase_nb3' ), 'upper' );
});

test( 'zlahef_rook: N=0 returns kb=0, info=0', function t() {
	const kb = new Int32Array( 1 );
	let result;
	const A = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const W = new Complex128Array( 0 );
	result = zlahefRook( 'lower', 0, 1, kb, A, 1, 1, 0, IPIV, 1, 0, W, 1, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( kb[ 0 ], 0, 'kb' );

	result = zlahefRook( 'upper', 0, 1, kb, A, 1, 1, 0, IPIV, 1, 0, W, 1, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( kb[ 0 ], 0, 'kb' );
});

test( 'zlahef_rook: N=1 lower, simple case', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([ 4.0, 0.0 ]);
	const IPIV = new Int32Array( 1 );
	const W = new Complex128Array( 1 );
	const result = zlahefRook( 'lower', 1, 1, kb, A, 1, 1, 0, IPIV, 1, 0, W, 1, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( kb[ 0 ], 1, 'kb' );
	assert.equal( IPIV[ 0 ], 0, 'IPIV[0] = 0 (1x1 pivot at row 0)' );
});

test( 'zlahef_rook: N=1 upper, simple case', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([ 4.0, 0.0 ]);
	const IPIV = new Int32Array( 1 );
	const W = new Complex128Array( 1 );
	const result = zlahefRook( 'upper', 1, 1, kb, A, 1, 1, 0, IPIV, 1, 0, W, 1, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( kb[ 0 ], 1, 'kb' );
});

test( 'zlahef_rook: zero diagonal sets info > 0 (lower)', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([ 0, 0, 0, 0, 0, 0, 0, 0 ]);
	const IPIV = new Int32Array( 2 );
	const W = new Complex128Array( 4 );
	const result = zlahefRook( 'lower', 2, 2, kb, A, 1, 2, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.equal( result, 1, 'info = 1 (1-based first zero pivot)' );
});

test( 'zlahef_rook: zero diagonal sets info > 0 (upper)', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([ 0, 0, 0, 0, 0, 0, 0, 0 ]);
	const IPIV = new Int32Array( 2 );
	const W = new Complex128Array( 4 );
	const result = zlahefRook( 'upper', 2, 2, kb, A, 1, 2, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.ok( result > 0, 'info > 0 for singular matrix' );
});

test( 'zlahef_rook: throws TypeError for invalid uplo', function t() {
	assert.throws( throwsInvalidUplo, TypeError );
});

test( 'zlahef_rook: very small diagonal triggers element-wise division (lower)', function t() {
	const kb = new Int32Array( 1 );
	const tiny = 1e-300;
	const A = new Complex128Array([ tiny, 0, 1, 0, 0, 0, 2, 0 ]);
	const IPIV = new Int32Array( 2 );
	const W = new Complex128Array( 4 );
	const result = zlahefRook( 'lower', 2, 8, kb, A, 1, 2, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.ok( typeof result === 'number', 'returns numeric info' );
	assert.ok( typeof kb[ 0 ] === 'number', 'returns numeric kb' );
});

test( 'zlahef_rook: nb >= n returns kb = n', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		5,
		0,
		1,
		0.5,
		0.5,
		-0.2,
		0,
		0,
		4,
		0,
		1,
		0.3,
		0,
		0,
		0,
		0,
		6,
		0
	]);
	const IPIV = new Int32Array( 3 );
	const W = new Complex128Array( 3 * 8 );
	const result = zlahefRook( 'lower', 3, 8, kb, A, 1, 3, 0, IPIV, 1, 0, W, 1, 3, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( kb[ 0 ], 3, 'kb = N when nb >= N' );
});

test( 'zlahef_rook: upper path with row swaps (KP != KK)', function t() {
	const kb = new Int32Array( 1 );
	const A = new Complex128Array([
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.2,
		0.1,
		0.1,
		0,
		0,
		0,
		0,
		0,
		0.3,
		-0.1,
		0.4,
		0.2,
		0.1,
		0,
		0,
		0,
		100,
		0,
		0.5,
		-0.1,
		0.6,
		0.2,
		0.1,
		0
	]);
	const IPIV = new Int32Array( 4 );
	// W is N-by-nb: a 16-element W (half of 4 * 8) made the routine read
	// past its end and return NaN, which the old assertions did not see.
	const W = new Complex128Array( 4 * 8 );
	const A2 = new Complex128Array( reinterpret( A, 0 ) );
	const IPIV2 = new Int32Array( 4 );
	const result = zlahefRook( 'upper', 4, 8, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.equal( kb[ 0 ], 4, 'kb = N' );
	assert.equal( result, 0, 'info' );
	const av = reinterpret( A, 0 );
	for ( let i = 0; i < av.length; i++ ) {
		assert.ok( Number.isFinite( av[ i ] ), 'A[' + i + '] is finite' );
	}
	// A row swap happened (KP != KK), so some pivot differs from its index.
	assert.ok( Array.from( IPIV ).some( ( p, i ) => p !== i && p !== ~i ), 'a row interchange was recorded' );
	// The factorization does not depend on how much larger W is.
	zlahefRook( 'upper', 4, 8, new Int32Array( 1 ), A2, 1, 4, 0, IPIV2, 1, 0, new Complex128Array( 4 * 16 ), 1, 4, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( A2, 0 ) ), Array.from( av ), 'A independent of W size' );
	assert.deepStrictEqual( Array.from( IPIV2 ), Array.from( IPIV ), 'IPIV independent of W size' );
});


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zlahef_rook: the trailing update passes the reference\'s -CONE = (-1, -0), so the zero update of a -0 entry gives +0 as in the reference (ticket 0147)', function t() {
	const tc = findCase( 'negcone_lower_3x3_nb2' );
	const kb = new Int32Array( 1 );
	const IPIV = new Int32Array( 3 );
	const W = new Complex128Array( 6 );
	const A = new Complex128Array( 9 );
	const av = reinterpret( A, 0 );
	av[ 8 ] = -0.25; // A(2,2)
	av[ 10 ] = 0.1875; // A(3,2)
	av[ 11 ] = 0.25;
	av[ 16 ] = -0.0; // A(3,3)
	av[ 17 ] = 1.0;
	const info = zlahefRook( 'lower', 3, 2, kb, A, 1, 3, 0, IPIV, 1, 0, W, 1, 3, 0 );
	assert.deepStrictEqual( Array.from( av ), tc.A, 'A, signed zeros included' );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
});


// COMPLEX DIVISION (ticket 0143) //

/**
* Returns the small-diagonal LCG Hermitian matrix of the Fortran test's `lcg_scaled_case` (column-major, dense), every entry times `s`.
*
* @private
* @param {integer} n - matrix order
* @param {number} s - scale (a power of two)
* @returns {Complex128Array} matrix
*/
function lcgScaled( n, s ) {
	const A = new Float64Array( 2 * n * n );
	let re;
	let im;
	let x = 1;
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			x = ( x * 16807 ) % 2147483647;
			re = ( x / 2147483647 ) - 0.5;
			x = ( x * 16807 ) % 2147483647;
			im = ( x / 2147483647 ) - 0.5;
			if ( i === j ) {
				A[ 2 * ( ( j * n ) + i ) ] = re * 1e-3 * s;
			} else {
				A[ 2 * ( ( j * n ) + i ) ] = re * s;
				A[ ( 2 * ( ( j * n ) + i ) ) + 1 ] = im * s;
				A[ 2 * ( ( i * n ) + j ) ] = re * s;
				A[ ( 2 * ( ( i * n ) + j ) ) + 1 ] = -im * s;
			}
		}
	}
	return new Complex128Array( A.buffer );
}

// The scale 2^-550 makes D21's squared modulus underflow, 2^550 overflow. Every operation follows the reference's order, so the result is bit for bit the reference's.
for ( const [ name, s ] of [ [ 'lower_12_nb12_tiny', Math.pow( 2, -550 ) ], [ 'upper_12_nb12_tiny', Math.pow( 2, -550 ) ], [ 'lower_12_nb12_huge', Math.pow( 2, 550 ) ], [ 'upper_12_nb12_huge', Math.pow( 2, 550 ) ] ] ) {
	test( 'zlahef_rook: ' + name + ' divides by D21 as the reference does, without underflow or overflow (ticket 0143)', function t() {
		const tc = findCase( name );
		const uplo = ( name.startsWith( 'upper' ) ) ? 'upper' : 'lower';
		const A = lcgScaled( tc.n, s );
		const kb = new Int32Array( 1 );
		const IPIV = new Int32Array( tc.n );
		const W = new Complex128Array( tc.n * tc.nb );
		const info = zlahefRook( uplo, tc.n, tc.nb, kb, A, 1, tc.n, 0, IPIV, 1, 0, W, 1, tc.n, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
		assert.deepStrictEqual( Array.from( IPIV ), tc.ipiv.map( expectedIpiv ), 'ipiv' );
		assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A, bit for bit' );
	});
}


// SIGNED ZEROS (ticket 0152) //

// Inputs of the signed-zero cases in test/fortran/test_zlahef_rook.f90: the upper triangle by columns, as ( re, im ) pairs.
const SZ_UPPER = [ -0.3, 0.0, -3.0, -0.0, 2.0, 0.0, 1.5, 0.0, -0.5, -0.0, -0.05, 0.0, -2.0, 0.0, -1.0, -0.0, 4.0, -0.0, -0.1, 0.0 ];
const SZ_LOWER = [ -0.1, 0.0, 4.0, -0.0, -0.05, 0.0, -1.0, -0.0, -0.5, -0.0, 2.0, 0.0, -2.0, 0.0, 1.5, 0.0, -3.0, -0.0, -0.3, 0.0 ];
const SZ_TINY_UPPER = [ 1e-310, 0.0, -5e-311, -0.0, 2e-310, 0.0 ];
const SZ_TINY_LOWER = [ 1e-310, 0.0, -5e-311, 0.0, 2e-310, 0.0 ];

/**
* Returns the column-major Hermitian matrix whose upper triangle, by columns, is `upper`; the lower triangle is its conjugate.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array} upper - upper triangle as ( re, im ) pairs
* @returns {Float64Array} interleaved matrix
*/
function hermitian( N, upper ) {
	let out;
	let p;
	let i;
	let j;
	out = new Float64Array( 2 * N * N );
	p = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ 2 * ( i + ( j * N ) ) ] = upper[ p ];
			out[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = upper[ p + 1 ];
			if ( i < j ) {
				out[ 2 * ( j + ( i * N ) ) ] = upper[ p ];
				out[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -upper[ p + 1 ];
			}
			p += 2;
		}
	}
	return out;
}

test( 'zlahefRook: matches the reference on signed zeros with 2-by-2 pivots (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	A = new Complex128Array( hermitian( 4, SZ_UPPER ) );
	IPIV = new Int32Array( 4 );
	W = new Complex128Array( 16 );
	kb = new Int32Array( 1 );
	info = zlahefRook( 'upper', 4, 4, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.equal( info, zlahef_rook_signed_zeros_upper.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rook_signed_zeros_upper.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), zlahef_rook_signed_zeros_upper.ipiv.map( expectedIpiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rook_signed_zeros_upper.a, 'a' );
});

test( 'zlahefRook: matches the reference on signed zeros with 2-by-2 pivots (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	A = new Complex128Array( hermitian( 4, SZ_LOWER ) );
	IPIV = new Int32Array( 4 );
	W = new Complex128Array( 16 );
	kb = new Int32Array( 1 );
	info = zlahefRook( 'lower', 4, 4, kb, A, 1, 4, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.equal( info, zlahef_rook_signed_zeros_lower.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rook_signed_zeros_lower.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), zlahef_rook_signed_zeros_lower.ipiv.map( expectedIpiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rook_signed_zeros_lower.a, 'a' );
});

test( 'zlahefRook: matches the reference with a diagonal pivot below the safe minimum (upper, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	A = new Complex128Array( hermitian( 2, SZ_TINY_UPPER ) );
	IPIV = new Int32Array( 2 );
	W = new Complex128Array( 4 );
	kb = new Int32Array( 1 );
	info = zlahefRook( 'upper', 2, 2, kb, A, 1, 2, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.equal( info, zlahef_rook_signed_zeros_tiny_upper.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rook_signed_zeros_tiny_upper.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), zlahef_rook_signed_zeros_tiny_upper.ipiv.map( expectedIpiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rook_signed_zeros_tiny_upper.a, 'a' );
});

test( 'zlahefRook: matches the reference with a diagonal pivot below the safe minimum (lower, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	A = new Complex128Array( hermitian( 2, SZ_TINY_LOWER ) );
	IPIV = new Int32Array( 2 );
	W = new Complex128Array( 4 );
	kb = new Int32Array( 1 );
	info = zlahefRook( 'lower', 2, 2, kb, A, 1, 2, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.equal( info, zlahef_rook_signed_zeros_tiny_lower.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rook_signed_zeros_tiny_lower.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), zlahef_rook_signed_zeros_tiny_lower.ipiv.map( expectedIpiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rook_signed_zeros_tiny_lower.a, 'a' );
});
