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

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zsytri from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zsytri.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
}

function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

function convertIPIV( fipiv ) {
	const out = new Int32Array( fipiv.length );
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out[ i ] = fipiv[ i ] - 1;
		} else if ( fipiv[ i ] < 0 ) {
			out[ i ] = fipiv[ i ];
		}
	}
	return out;
}

function checkA( buf, expected, N, lda, ldaFixture, msg, tol ) {
	let col, row, idxA, idxF;
	for ( col = 0; col < N; col++ ) {
		for ( row = 0; row < N; row++ ) {
			idxA = ( ( col * lda ) + row ) * 2;
			idxF = ( ( col * ldaFixture ) + row ) * 2;
			assertClose( buf[ idxA ], expected[ idxF ], tol, format( '%s.re[%d,%d]', msg, row, col ) );
			assertClose( buf[ idxA + 1 ], expected[ idxF + 1 ], tol, format( '%s.im[%d,%d]', msg, row, col ) );
		}
	}
}

function buildAFromFixture( N, fixtureA, ldaFixture ) {
	const arr = new Complex128Array( N * N );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	let col, row, idxA, idxF;
	for ( col = 0; col < N; col++ ) {
		for ( row = 0; row < N; row++ ) {
			idxA = ( ( col * N ) + row ) * 2;
			idxF = ( ( col * ldaFixture ) + row ) * 2;
			buf[ idxA ] = fixtureA[ idxF ];
			buf[ idxA + 1 ] = fixtureA[ idxF + 1 ];
		}
	}
	return arr;
}

function viewBuf( cmplxArr ) {
	return new Float64Array( cmplxArr.buffer, cmplxArr.byteOffset, cmplxArr.length * 2 );
}

function runCase( factoredName, expectedName, uplo, N ) {
	let expected, IPIV, WORK, info, A, buf;

	if ( N === 0 ) {
		A = new Complex128Array( 1 );
		IPIV = new Int32Array( 1 );
		WORK = new Complex128Array( 1 );
		info = zsytri( uplo, 0, A, 1, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
		expected = findCase( expectedName );
		assert.equal( info, expected.info, expectedName + ':info' );
		return;
	}

	const factored = findCase( factoredName );
	expected = findCase( expectedName );
	const ldaFixture = N;

	A = buildAFromFixture( N, factored.a, ldaFixture );
	IPIV = convertIPIV( factored.ipiv );
	WORK = new Complex128Array( N );

	info = zsytri( uplo, N, A, 1, N, 0, IPIV, 1, 0, WORK, 1, 0 );

	assert.equal( info, expected.info, expectedName + ':info' );
	if ( expected.a ) {
		buf = viewBuf( A );
		checkA( buf, expected.a, N, N, ldaFixture, expectedName, 1e-9 );
	}
}


// TESTS //

test( 'zsytri: main export is a function', function t() {
	assert.strictEqual( typeof zsytri, 'function', 'is a function' );
});

test( 'zsytri: n0 (N=0 quick return)', function t() {
	runCase( 'n0', 'n0', 'upper', 0 );
});

test( 'zsytri: n1_upper', function t() {
	runCase( 'n1_upper_factored', 'n1_upper', 'upper', 1 );
});

test( 'zsytri: n1_lower', function t() {
	runCase( 'n1_lower_factored', 'n1_lower', 'lower', 1 );
});

test( 'zsytri: 3x3_upper (1x1 pivots)', function t() {
	runCase( '3x3_upper_factored', '3x3_upper', 'upper', 3 );
});

test( 'zsytri: 3x3_lower (1x1 pivots)', function t() {
	runCase( '3x3_lower_factored', '3x3_lower', 'lower', 3 );
});

test( 'zsytri: 4x4_upper_indef (2x2 pivots)', function t() {
	runCase( '4x4_upper_indef_factored', '4x4_upper_indef', 'upper', 4 );
});

test( 'zsytri: 4x4_lower_indef (2x2 pivots)', function t() {
	runCase( '4x4_lower_indef_factored', '4x4_lower_indef', 'lower', 4 );
});

test( 'zsytri: singular_lower (info > 0)', function t() {
	runCase( 'singular_lower_factored', 'singular_lower', 'lower', 2 );
});

test( 'zsytri: singular_upper (info > 0)', function t() {
	runCase( 'singular_upper_factored', 'singular_upper', 'upper', 2 );
});

test( 'zsytri: 4x4_upper_swap (with interchanges)', function t() {
	runCase( '4x4_upper_swap_factored', '4x4_upper_swap', 'upper', 4 );
});

test( 'zsytri: 4x4_lower_swap (with interchanges)', function t() {
	runCase( '4x4_lower_swap_factored', '4x4_lower_swap', 'lower', 4 );
});

test( 'zsytri: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zsytri( 'bogus', 1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zsytri: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zsytri( 'upper', -1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zsytri: a real 2x2 pivot block matches the reference bit for bit, signed zeros included (-AKKP1 / D is the negated quotient)', function t() {
	let expected, info, IPIV, WORK, buf, A, i;
	const cases = [
		[ 'upper', 'real_2x2_pivot_upper', -1 ],
		[ 'lower', 'real_2x2_pivot_lower', -2 ]
	];
	for ( i = 0; i < cases.length; i++ ) {
		expected = findCase( cases[ i ][ 1 ] );
		A = new Complex128Array( [ 2.0, 0.0, 1.0, 0.0, 1.0, 0.0, 3.0, 0.0 ] );
		IPIV = new Int32Array( [ cases[ i ][ 2 ], cases[ i ][ 2 ] ] );
		WORK = new Complex128Array( 2 );
		info = zsytri( cases[ i ][ 0 ], 2, A, 1, 2, 0, IPIV, 1, 0, WORK, 1, 0 );
		assert.equal( info, expected.info, cases[ i ][ 1 ] + ':info' );
		buf = viewBuf( A );
		assert.deepStrictEqual( Array.from( buf ), expected.a, cases[ i ][ 1 ] );
	}
});
