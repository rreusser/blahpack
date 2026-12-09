/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dgeqrf from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import _3x3 from './fixtures/3x3.json' with { type: 'json' };
import _4x3 from './fixtures/4x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import large_65x65 from './fixtures/large_65x65.json' with { type: 'json' };

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr;
	let scale;
	let i;
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / scale;
		if ( !( relErr <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
		}
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode dlarfg's dnrm2 keeps its own summation order (ticket 0133), so entries at rounding level
* differ from the reference.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance (default mode)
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
* ExtractMatrix.
*
* @private
* @param {*} A - A
* @param {*} M - M
* @param {*} N - N
* @param {*} lda - lda
* @returns {*} result
*/
function extractMatrix( A, M, N, lda ) {
	const out = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( A[ i + j * lda ] );
		}
	}
	return out;
}

test( 'dgeqrf: 3x3', function t() {

	const tc = _3x3;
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
	const info = dgeqrf( 3, 3, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, 3, 3, 3 ), tc.A, 1e-14, 'A' );
	assertFixture( TAU, tc.TAU, 1e-14, 'TAU' );
});

test( 'dgeqrf: 4x3', function t() {

	const tc = _4x3;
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
	const info = dgeqrf( 4, 3, A, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, 4, 3, 4 ), tc.A, 1e-14, 'A' );
	assertFixture( TAU, tc.TAU, 1e-14, 'TAU' );
});

test( 'dgeqrf: N=0', function t() {

	const tc = n_zero;
	const A = new Float64Array( 9 );
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 32 );
	const info = dgeqrf( 3, 0, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
});

test( 'dgeqrf: throws RangeError when WORK is null', function t() {
	assert.throws( function() {
		dgeqrf( 3, 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'dgeqrf: throws RangeError when WORK is one element below max(1,N)', function t() {
	assert.throws( function() {
		dgeqrf( 3, 3, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	}, RangeError );
	assert.throws( function() {
		dgeqrf( 70, 70, new Float64Array( 4900 ), 1, 70, 0, new Float64Array( 70 ), 1, 0, new Float64Array( 70 ), 1, 1 );
	}, RangeError );
});

test( 'dgeqrf: large 65x65 (blocked path)', function t() {
	let i, j;

	const tc = large_65x65;
	const M = 65;
	const N = 65;
	const LDA = 70;
	const A = new Float64Array( LDA * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			if ( i === j ) {
				A[ i + j * LDA ] = 10.0;
			} else {
				A[ i + j * LDA ] = 1.0 / ( Math.abs( i - j ) + 1 );
			}
		}
	}
	const TAU = new Float64Array( Math.min( M, N ) );
	const WORK = new Float64Array( ( N * 32 ) + ( 32 * 32 ) );
	const info = dgeqrf( M, N, A, 1, LDA, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( extractMatrix( A, M, N, LDA ), tc.A, 1e-12, 'A' );
	assertFixture( TAU, tc.TAU, 1e-12, 'TAU' );
});

/**
* Factors a deterministic 140-by-140 matrix with a WORK of `lwork` elements (from offset 3) and returns the factored A and TAU.
*
* @private
* @param {NonNegativeInteger} lwork - workspace length
* @returns {Object} factored `A` and `TAU`
*/
function factor140( lwork ) {
	const M = 140;
	const N = 140;
	const A = new Float64Array( M * N );
	let i;
	for ( i = 0; i < M * N; i++ ) {
		A[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( M + 1 ) === 0 ) ? 4.0 : 0.0 );
	}
	const TAU = new Float64Array( N );
	const WORK = new Float64Array( lwork + 3 );
	const info = dgeqrf( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 3 );
	assert.strictEqual( info, 0 );
	return {
		'A': A,
		'TAU': TAU
	};
}

test( 'dgeqrf: WORK of the reference minimum N (unblocked fallback) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 );
	assertArrayClose( out.A, opt.A, 1e-12, 'A' );
	assertArrayClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});

test( 'dgeqrf: WORK of 8*N (shrunk block size NB = 8) matches the optimum N*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 * 8 );
	assertArrayClose( out.A, opt.A, 1e-12, 'A' );
	assertArrayClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});


// CROSSOVER (ticket 0049) //

test( 'dgeqrf: below the crossover NX = ILAENV(3) = 128 the unblocked code runs at the optimal WORK, leaving WORK past N untouched, 100x100', function t() {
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
	const info = dgeqrf( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		assert.ok( Number.isFinite( Av[ i ] ), 'A[' + i + '] is finite' );
	}

	// The reference's unblocked dgeqr2 uses only WORK(1:N); the blocked path would write T and the update workspace past it:
	for ( i = 1 * N; i < Wv.length; i++ ) {
		assert.ok( Number.isNaN( Wv[ i ] ), 'WORK[' + i + '] untouched (NaN)' );
	}
});
