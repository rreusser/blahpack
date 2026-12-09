/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgeqrfp from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

import fixtureBasic4x3 from './fixtures/basic_4x3.json' with { type: 'json' };
import fixtureSquare3x3 from './fixtures/square_3x3.json' with { type: 'json' };
import fixtureMZero from './fixtures/m_zero.json' with { type: 'json' };
import fixtureNZero from './fixtures/n_zero.json' with { type: 'json' };
import fixtureWide3x4 from './fixtures/wide_3x4.json' with { type: 'json' };
import fixtureLarge40x35 from './fixtures/large_40x35.json' with { type: 'json' };
import fixtureLarge65x65 from './fixtures/large_65x65.json' with { type: 'json' };


// FUNCTIONS //

/**
* Asserts two scalars are close.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* @private
* @param {Object} actual - actual array-like
* @param {Object} expected - expected array-like
* @param {number} tol - relative tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: zlarfgp's dznrm2 keeps its own summation order (ticket 0133), so
	// entries at rounding level (mathematically zero) differ from the reference
	// by rounding, which only the array's scale can judge.
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Verifies that R diagonal elements are real and non-negative.
*
* @private
* @param {Complex128Array} a - factored matrix
* @param {integer} M - number of rows (leading dim)
* @param {integer} K - min(M,N)
*/
function checkDiag( a, M, K ) {
	const av = reinterpret( a, 0 );
	let i;
	for ( i = 0; i < K; i++ ) {
		assert.ok( av[ 2 * ( i + ( i * M ) ) ] >= 0, 'R diag non-negative' );
		assert.strictEqual( av[ ( 2 * ( i + ( i * M ) ) ) + 1 ], 0, 'R diag imag zero' );
	}
}


// TESTS //

test( 'zgeqrfp: basic_4x3', function t() {

	const a = new Complex128Array([
		1,
		2,
		3,
		4,
		5,
		6,
		7,
		8,
		9,
		1,
		2,
		3,
		4,
		5,
		6,
		7,
		8,
		9,
		1,
		2,
		3,
		4,
		5,
		6
	]);
	const tau = new Complex128Array( 3 );
	const work = new Complex128Array( 100 );
	const info = zgeqrfp( 4, 3, a, 1, 4, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureBasic4x3.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), fixtureBasic4x3.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), fixtureBasic4x3.tau, 1e-10, 'tau' );
	checkDiag( a, 4, 3 );
});

test( 'zgeqrfp: square_3x3', function t() {

	const a = new Complex128Array([
		1,
		1,
		0,
		1,
		1,
		0,
		2,
		0.5,
		1,
		1,
		0.5,
		0.5,
		0,
		1,
		1,
		0,
		2,
		2
	]);
	const tau = new Complex128Array( 3 );
	const work = new Complex128Array( 100 );
	const info = zgeqrfp( 3, 3, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureSquare3x3.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), fixtureSquare3x3.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), fixtureSquare3x3.tau, 1e-10, 'tau' );
	checkDiag( a, 3, 3 );
});

test( 'zgeqrfp: m_zero quick return', function t() {

	const a = new Complex128Array( 2 );
	const tau = new Complex128Array( 2 );
	const work = new Complex128Array( 10 );
	const info = zgeqrfp( 0, 3, a, 1, 1, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureMZero.info, 1e-14, 'info' );
});

test( 'zgeqrfp: n_zero quick return', function t() {

	const a = new Complex128Array( 10 );
	const tau = new Complex128Array( 2 );
	const work = new Complex128Array( 10 );
	const info = zgeqrfp( 4, 0, a, 1, 4, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureNZero.info, 1e-14, 'info' );
});

test( 'zgeqrfp: wide_3x4', function t() {

	const a = new Complex128Array([
		1,
		1,
		2,
		0,
		3,
		2,
		4,
		1,
		5,
		3,
		6,
		0.5,
		7,
		1,
		8,
		2,
		9,
		0,
		0,
		1,
		1.5,
		2.5,
		3.5,
		4.5
	]);
	const tau = new Complex128Array( 3 );
	const work = new Complex128Array( 100 );
	const info = zgeqrfp( 3, 4, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureWide3x4.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), fixtureWide3x4.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), fixtureWide3x4.tau, 1e-10, 'tau' );
	checkDiag( a, 3, 3 );
});

test( 'zgeqrfp: large_40x35 (blocked path)', function t() {
	let idx, i, j;

	const M = 40;
	const N = 35;
	const a = new Complex128Array( M * N );
	const av = reinterpret( a, 0 );
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= M; i++ ) {
			idx = 2 * ( ( i - 1 ) + ( ( j - 1 ) * M ) );
			av[ idx ] = ( ( ( i * 7 ) + ( j * 13 ) ) % 100 ) / 10.0;
			av[ idx + 1 ] = ( ( ( i * 11 ) + ( j * 3 ) ) % 100 ) / 10.0;
		}
	}
	const tau = new Complex128Array( N );
	const work = new Complex128Array( N * 64 );
	const info = zgeqrfp( M, N, a, 1, M, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureLarge40x35.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), fixtureLarge40x35.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), fixtureLarge40x35.tau, 1e-10, 'tau' );
	checkDiag( a, M, Math.min( M, N ) );
});

test( 'zgeqrfp: large_65x65 (blocked path with cleanup)', function t() {
	let idx, i, j;

	const M = 65;
	const N = 65;
	const a = new Complex128Array( M * N );
	const av = reinterpret( a, 0 );
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= M; i++ ) {
			idx = 2 * ( ( i - 1 ) + ( ( j - 1 ) * M ) );
			av[ idx ] = ( ( ( i * 5 ) + ( j * 17 ) ) % 97 ) / 10.0;
			av[ idx + 1 ] = ( ( ( i * 13 ) + ( j * 7 ) ) % 97 ) / 10.0;
		}
	}
	const tau = new Complex128Array( N );
	const work = new Complex128Array( N * 64 );
	const info = zgeqrfp( M, N, a, 1, M, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, fixtureLarge65x65.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), fixtureLarge65x65.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), fixtureLarge65x65.tau, 1e-10, 'tau' );
	checkDiag( a, M, Math.min( M, N ) );
});

test( 'zgeqrfp: validates M', function t() {
	const work = new Complex128Array( 9 );
	const tau = new Complex128Array( 3 );
	const a = new Complex128Array( 9 );
	assert.throws( function throws() {
		zgeqrfp( -1, 3, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	}, RangeError );
});

test( 'zgeqrfp: validates N', function t() {
	const work = new Complex128Array( 9 );
	const tau = new Complex128Array( 3 );
	const a = new Complex128Array( 9 );
	assert.throws( function throws() {
		zgeqrfp( 3, -1, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	}, RangeError );
});


// WORKSPACE ADAPTATION (ticket 0100) //

/**
* Asserts that two arrays agree normwise (each error relative to the largest magnitude in the array).
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {number} tol - normwise relative tolerance
* @param {string} msg - assertion message
*/
function assertWorkClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ' length' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		// Normwise: blocked and unblocked paths apply the reflectors in different orders, so small entries differ at rounding level.
		if ( !( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		}
	}
}

/**
* Factors a deterministic 140-by-140 matrix with a WORK of `lwork` elements (from offset 3).
*
* @private
* @param {NonNegativeInteger} lwork - workspace length
* @returns {Object} factored `A` and `TAU`
*/
function factor140( lwork ) {
	const A = new Complex128Array( 140 * 140 );
	let i;
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < 2 * 140 * 140; i++ ) {
		Av[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( 2 * 141 ) === 0 ) ? 4.0 : 0.0 );
	}
	const TAU = new Complex128Array( 140 );
	const WORK = new Complex128Array( lwork + 3 );
	const info = zgeqrfp( 140, 140, A, 1, 140, 0, TAU, 1, 0, WORK, 1, 3 );
	assert.strictEqual( info, 0 );
	return {
		'A': reinterpret( A, 0 ),
		'TAU': reinterpret( TAU, 0 )
	};
}

test( 'zgeqrfp: throws RangeError when WORK is one element below max(1,N), 140x140', function t() {
	assert.throws( function throws() {
		zgeqrfp( 140, 140, new Complex128Array( 19600 ), 1, 140, 0, new Complex128Array( 140 ), 1, 0, new Complex128Array( 140 ), 1, 1 );
	}, RangeError );
});

test( 'zgeqrfp: WORK of the reference minimum N (unblocked fallback) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 );
	assertWorkClose( out.A, opt.A, 1e-11, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-11, 'TAU' );
});

test( 'zgeqrfp: WORK of 8*N (shrunk block size NB = 8) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 * 8 );
	assertWorkClose( out.A, opt.A, 1e-11, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-11, 'TAU' );
});


// CROSSOVER (ticket 0049) //

test( 'zgeqrfp: below the crossover NX = ILAENV(3) = 128 the unblocked code runs at the optimal WORK, leaving WORK past N untouched, 100x100', function t() {
	const M = 100;
	const N = 100;
	const A = new Complex128Array( M * N );
	const TAU = new Complex128Array( 100 );
	const WORK = new Complex128Array( N * 32 );
	let i;
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( 2 * ( M + 1 ) ) === 0 ) ? 4.0 : 0.0 );
	}
	const Wv = reinterpret( WORK, 0 );
	for ( i = 0; i < Wv.length; i++ ) {
		Wv[ i ] = NaN;
	}
	const info = zgeqrfp( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		assert.ok( Number.isFinite( Av[ i ] ), 'A[' + i + '] is finite' );
	}

	// The reference's unblocked zgeqr2p uses only WORK(1:N); the blocked path would write T and the update workspace past it:
	for ( i = 2 * N; i < Wv.length; i++ ) {
		assert.ok( Number.isNaN( Wv[ i ] ), 'WORK[' + i + '] untouched (NaN)' );
	}
});
