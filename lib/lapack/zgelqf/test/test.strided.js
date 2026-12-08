/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgelqf from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic_3x5 from './fixtures/basic_3x5.json' with { type: 'json' };
import square_4x4 from './fixtures/square_4x4.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import wide_2x5 from './fixtures/wide_2x5.json' with { type: 'json' };
import tall_4x3 from './fixtures/tall_4x3.json' with { type: 'json' };
import large_35x50 from './fixtures/large_35x50.json' with { type: 'json' };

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
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: zlarfg's dznrm2 keeps its own summation order (ticket 0133), so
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

// TESTS //

test( 'zgelqf: basic 3x5 matrix', function t() {

	const tc = basic_3x5;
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
		6,
		7,
		1,
		2,
		3,
		4,
		5
	]);
	const tau = new Complex128Array( 3 );
	const work = new Complex128Array( 100 );
	const info = zgelqf( 3, 5, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: square 4x4 matrix', function t() {

	const tc = square_4x4;
	const a = new Complex128Array([
		1,
		1,
		0,
		1,
		1,
		0,
		2,
		0.5,
		2,
		0.5,
		1,
		1,
		0.5,
		0.5,
		3,
		1,
		0,
		1,
		1,
		0,
		2,
		2,
		1,
		1,
		3,
		0,
		0.5,
		1.5,
		1,
		2,
		4,
		0.5
	]);
	const tau = new Complex128Array( 4 );
	const work = new Complex128Array( 100 );
	const info = zgelqf( 4, 4, a, 1, 4, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: M=0 quick return', function t() {

	const a = new Complex128Array( 2 );
	const tau = new Complex128Array( 2 );
	const work = new Complex128Array( 10 );
	const info = zgelqf( 0, 5, a, 1, 1, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, 0, 1e-14, 'info' );
});

test( 'zgelqf: N=0 quick return', function t() {

	const a = new Complex128Array( 10 );
	const tau = new Complex128Array( 2 );
	const work = new Complex128Array( 10 );
	const info = zgelqf( 3, 0, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, 0, 1e-14, 'info' );
});

test( 'zgelqf: 1x1 matrix', function t() {

	const tc = one_by_one;
	const a = new Complex128Array( [ 5, 3 ] );
	const tau = new Complex128Array( 1 );
	const work = new Complex128Array( 10 );
	const info = zgelqf( 1, 1, a, 1, 1, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: wide 2x5 matrix', function t() {

	const tc = wide_2x5;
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
		1
	]);
	const tau = new Complex128Array( 2 );
	const work = new Complex128Array( 100 );
	const info = zgelqf( 2, 5, a, 1, 2, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: tall 4x3 matrix (M > N)', function t() {

	const tc = tall_4x3;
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
	const info = zgelqf( 4, 3, a, 1, 4, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: works with offset', function t() {

	const tc = square_4x4;
	const pad = 2;
	const a = new Complex128Array( pad + 16 );
	const av = reinterpret( a, 0 );
	av.set([
		1,
		1,
		0,
		1,
		1,
		0,
		2,
		0.5,
		2,
		0.5,
		1,
		1,
		0.5,
		0.5,
		3,
		1,
		0,
		1,
		1,
		0,
		2,
		2,
		1,
		1,
		3,
		0,
		0.5,
		1.5,
		1,
		2,
		4,
		0.5
	], pad * 2 );
	const tau = new Complex128Array( pad + 4 );
	const work = new Complex128Array( 100 );
	const info = zgelqf( 4, 4, a, 1, 4, pad, tau, 1, pad, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose(reinterpret( a, 0 ).subarray( pad * 2, pad * 2 + 32 ), tc.a, 1e-10, 'a with offset');
	assertArrayClose(reinterpret( tau, 0 ).subarray( pad * 2, pad * 2 + 8 ), tc.tau, 1e-10, 'tau with offset');
});

test( 'zgelqf: throws RangeError when WORK is null', function t() {
	let tau, a;

	const tc = basic_3x5;
	a = new Complex128Array([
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
		6,
		7,
		1,
		2,
		3,
		4,
		5
	]);
	tau = new Complex128Array( 3 );
	assert.throws( function throws() {
		zgelqf( 3, 5, a, 1, 3, 0, tau, 1, 0, null, 1, 0 );
	}, RangeError, 'throws RangeError for null WORK' );

	// A caller-provided buffer of adequate size succeeds:
	const work = new Complex128Array( 100 );
	const info = zgelqf( 3, 5, a, 1, 3, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});

test( 'zgelqf: large 35x50 matrix (blocked path)', function t() {
	let idx, i, j;

	const tc = large_35x50;
	const M = 35;
	const N = 50;
	const a = new Complex128Array( M * N );
	const av = reinterpret( a, 0 );
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= M; i++ ) {
			idx = 2 * ( ( i - 1 ) + ( j - 1 ) * M );
			av[ idx ] = ( ( i * 7 + j * 13 ) % 100 ) / 10.0;
			av[ idx + 1 ] = ( ( i * 11 + j * 3 ) % 100 ) / 10.0;
		}
	}
	const tau = new Complex128Array( M );
	const work = new Complex128Array( M * 64 );
	const info = zgelqf( M, N, a, 1, M, 0, tau, 1, 0, work, 1, 0 );
	assertClose( info, tc.info, 1e-14, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-10, 'a' );
	assertArrayClose( reinterpret( tau, 0 ), tc.tau, 1e-10, 'tau' );
});


// WORKSPACE ADAPTATION (ticket 0100) //

/**
* Asserts that two arrays agree to a relative tolerance.
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertWorkClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ' length' );
	// Normwise: different blockings apply the reflectors in different orders, so
	// entries at rounding level (mathematically zero) differ by rounding, which
	// only the array's scale can judge.
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		if ( !( Math.abs( actual[ i ] - expected[ i ] ) <= tol * scale ) ) {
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
	const info = zgelqf( 140, 140, A, 1, 140, 0, TAU, 1, 0, WORK, 1, 3 );
	assert.strictEqual( info, 0 );
	return {
		'A': reinterpret( A, 0 ),
		'TAU': reinterpret( TAU, 0 )
	};
}

test( 'zgelqf: throws RangeError when WORK is one element below max(1,M), 140x140', function t() {
	assert.throws( function throws() {
		zgelqf( 140, 140, new Complex128Array( 19600 ), 1, 140, 0, new Complex128Array( 140 ), 1, 0, new Complex128Array( 140 ), 1, 1 );
	}, RangeError );
});

test( 'zgelqf: WORK of the reference minimum M (unblocked fallback) matches the optimum M*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 );
	assertWorkClose( out.A, opt.A, 1e-11, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-11, 'TAU' );
});

test( 'zgelqf: WORK of 8*M (shrunk block size NB = 8) matches the optimum M*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 * 8 );
	assertWorkClose( out.A, opt.A, 1e-11, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-11, 'TAU' );
});


// CROSSOVER (ticket 0049) //

test( 'zgelqf: below the crossover NX = ILAENV(3) = 128 the unblocked code runs at the optimal WORK, leaving WORK past M untouched, 100x100', function t() {
	const M = 100;
	const N = 100;
	const A = new Complex128Array( M * N );
	const TAU = new Complex128Array( 100 );
	const WORK = new Complex128Array( M * 32 );
	let i;
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( 2 * ( M + 1 ) ) === 0 ) ? 4.0 : 0.0 );
	}
	const Wv = reinterpret( WORK, 0 );
	for ( i = 0; i < Wv.length; i++ ) {
		Wv[ i ] = NaN;
	}
	const info = zgelqf( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		assert.ok( Number.isFinite( Av[ i ] ), 'A[' + i + '] is finite' );
	}

	// The reference's unblocked zgelq2 uses only WORK(1:M); the blocked path would write T and the update workspace past it:
	for ( i = 2 * M; i < Wv.length; i++ ) {
		assert.ok( Number.isNaN( Wv[ i ] ), 'WORK[' + i + '] untouched (NaN)' );
	}
});
