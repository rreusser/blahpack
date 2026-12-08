/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, no-underscore-dangle, camelcase */

import test from 'node:test';
import assert from 'node:assert/strict';
import { format } from '../../../util.js';
import dgeqrfp from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

import fixture3x3 from './fixtures/3x3.json' with { type: 'json' };
import fixture4x3 from './fixtures/4x3.json' with { type: 'json' };
import fixtureNZero from './fixtures/n_zero.json' with { type: 'json' };
import fixtureLarge from './fixtures/large_65x65.json' with { type: 'json' };


// FUNCTIONS //

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
* @throws {Error} if any element differs by more than `tol`
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, i;
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		if ( !( relErr <= tol ) ) {
			throw new Error( format( '%s[%d]: expected %f, got %f', msg, i, expected[ i ], actual[ i ] ) );
		}
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, to `tol` otherwise.
*
* In the default mode dlarfgp's dnrm2 keeps its own summation order (ticket 0133).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - relative tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

/**
* Extracts an M-by-N matrix from a column-major buffer with the given LDA.
*
* @private
* @param {Float64Array} A - packed buffer
* @param {integer} M - rows
* @param {integer} N - columns
* @param {integer} lda - leading dimension
* @returns {Array} extracted matrix in column-major order
*/
function extractMatrix( A, M, N, lda ) {
	const out = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( A[ i + ( j * lda ) ] );
		}
	}
	return out;
}


// TESTS //

test( 'dgeqrfp: 3x3', function t() {

	const tc = fixture3x3;
	const A = new Float64Array( 3 * 3 );
	A[ 0 ] = 2;
	A[ 1 ] = 1;
	A[ 2 ] = 3;
	A[ 3 ] = 1;
	A[ 4 ] = 4;
	A[ 5 ] = 2;
	A[ 6 ] = 3;
	A[ 7 ] = 2;
	A[ 8 ] = 5;
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 3 * 32 );
	const info = dgeqrfp( 3, 3, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, 3, 3, 3 ), tc.A, 1e-14, 'A' );
	assertFixture( TAU, tc.TAU, 1e-14, 'TAU' );

	// Verify R diagonal is non-negative
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 4 ] >= 0, 'R[1,1] non-negative' );
	assert.ok( A[ 8 ] >= 0, 'R[2,2] non-negative' );
});

test( 'dgeqrfp: 4x3', function t() {

	const tc = fixture4x3;
	const A = new Float64Array( 4 * 3 );
	A[ 0 ] = 2;
	A[ 1 ] = 1;
	A[ 2 ] = 3;
	A[ 3 ] = 1;
	A[ 4 ] = 1;
	A[ 5 ] = 4;
	A[ 6 ] = 2;
	A[ 7 ] = 3;
	A[ 8 ] = 3;
	A[ 9 ] = 2;
	A[ 10 ] = 5;
	A[ 11 ] = 1;
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 3 * 32 );
	const info = dgeqrfp( 4, 3, A, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, 4, 3, 4 ), tc.A, 1e-14, 'A' );
	assertFixture( TAU, tc.TAU, 1e-14, 'TAU' );
	assert.ok( A[ 0 ] >= 0, 'R[0,0] non-negative' );
	assert.ok( A[ 5 ] >= 0, 'R[1,1] non-negative' );
	assert.ok( A[ 10 ] >= 0, 'R[2,2] non-negative' );
});

test( 'dgeqrfp: N=0', function t() {

	const tc = fixtureNZero;
	const A = new Float64Array( 9 );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 32 );
	const info = dgeqrfp( 3, 0, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
});

test( 'dgeqrfp: M=0', function t() {

	const A = new Float64Array( 9 );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 32 );
	const info = dgeqrfp( 0, 3, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'dgeqrfp: throws RangeError when WORK is null', function t() {
	assert.throws( function() {
		dgeqrfp( 3, 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'dgeqrfp: throws RangeError when WORK is one element below max(1,N)', function t() {
	assert.throws( function() {
		dgeqrfp( 3, 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dgeqrfp: large 65x65 (blocked path)', function t() {
	let i, j;

	const tc = fixtureLarge;
	const M = 65;
	const N = 65;
	const LDA = 70;
	const A = new Float64Array( LDA * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			if ( i === j ) {
				A[ i + ( j * LDA ) ] = 10.0;
			} else {
				A[ i + ( j * LDA ) ] = 1.0 / ( Math.abs( i - j ) + 1 );
			}
		}
	}
	const TAU = new Float64Array( Math.min( M, N ) );
	const WORK = new Float64Array( ( N * 32 ) + ( 32 * 32 ) );
	const info = dgeqrfp( M, N, A, 1, LDA, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, M, N, LDA ), tc.A, 1e-12, 'A' );
	assertFixture( TAU, tc.TAU, 1e-12, 'TAU' );

	// Verify R diagonal non-negative
	for ( i = 0; i < Math.min( M, N ); i++ ) {
		assert.ok( A[ i + ( i * LDA ) ] >= 0, format( 'R[%d,%d] non-negative', i, i ) );
	}
});

test( 'dgeqrfp: validates M', function t() {
	const WORK = new Float64Array( 9 );
	const TAU = new Float64Array( 3 );
	const A = new Float64Array( 9 );
	assert.throws( function throws() {
		dgeqrfp( -1, 3, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'dgeqrfp: validates N', function t() {
	const WORK = new Float64Array( 9 );
	const TAU = new Float64Array( 3 );
	const A = new Float64Array( 9 );
	assert.throws( function throws() {
		dgeqrfp( 3, -1, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	}, RangeError );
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
	// only the array's scale can judge (ticket 0145).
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
	const A = new Float64Array( 140 * 140 );
	let i;
	for ( i = 0; i < 140 * 140; i++ ) {
		A[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % 141 === 0 ) ? 4.0 : 0.0 );
	}
	const TAU = new Float64Array( 140 );
	const WORK = new Float64Array( lwork + 3 );
	const info = dgeqrfp( 140, 140, A, 1, 140, 0, TAU, 1, 0, WORK, 1, 3 );
	assert.strictEqual( info, 0 );
	return {
		'A': A,
		'TAU': TAU
	};
}

test( 'dgeqrfp: throws RangeError when WORK is one element below max(1,N), 140x140', function t() {
	assert.throws( function throws() {
		dgeqrfp( 140, 140, new Float64Array( 19600 ), 1, 140, 0, new Float64Array( 140 ), 1, 0, new Float64Array( 140 ), 1, 1 );
	}, RangeError );
});

test( 'dgeqrfp: WORK of the reference minimum N (unblocked fallback) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 );
	assertWorkClose( out.A, opt.A, 1e-10, 'A' ); // dlarfgp's reflector entries amplify rounding more than dlarfg's
	assertWorkClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});

test( 'dgeqrfp: WORK of 8*N (shrunk block size NB = 8) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 * 8 );
	assertWorkClose( out.A, opt.A, 1e-10, 'A' ); // dlarfgp's reflector entries amplify rounding more than dlarfg's
	assertWorkClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});


// CROSSOVER (ticket 0049) //

test( 'dgeqrfp: below the crossover NX = ILAENV(3) = 128 the unblocked code runs at the optimal WORK, leaving WORK past N untouched, 100x100', function t() {
	const M = 100;
	const N = 100;
	const A = new Float64Array( M * N );
	const TAU = new Float64Array( 100 );
	const WORK = new Float64Array( N * 32 );
	let i;
	const Av = A;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( 1 * ( M + 1 ) ) === 0 ) ? 4.0 : 0.0 );
	}
	const Wv = WORK;
	for ( i = 0; i < Wv.length; i++ ) {
		Wv[ i ] = NaN;
	}
	const info = dgeqrfp( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		assert.ok( Number.isFinite( Av[ i ] ), 'A[' + i + '] is finite' );
	}

	// The reference's unblocked dgeqr2p uses only WORK(1:N); the blocked path would write T and the update workspace past it:
	for ( i = 1 * N; i < Wv.length; i++ ) {
		assert.ok( Number.isNaN( Wv[ i ] ), 'WORK[' + i + '] untouched (NaN)' );
	}
});
