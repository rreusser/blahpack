/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgelqf from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import _3x5 from './fixtures/3x5.json' with { type: 'json' };
import _5x3 from './fixtures/5x3.json' with { type: 'json' };
import _4x4 from './fixtures/4x4.json' with { type: 'json' };
import _1x1 from './fixtures/1x1.json' with { type: 'json' };
import _35x40 from './fixtures/35x40.json' with { type: 'json' };
import _2x6 from './fixtures/2x6.json' with { type: 'json' };

// FUNCTIONS //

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
	// Normwise: dlarfg's dnrm2 keeps its own summation order (ticket 0133), so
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
* Extract column-major sub-matrix of size M x N from flat array with leading dim LDA.
*
* @param {Float64Array} A - flat array
* @param {number} LDA - leading dimension
* @param {number} M - rows to extract
* @param {number} N - cols to extract
* @returns {Array} M*N values in column-major order
*/
function extractMatrix( A, LDA, M, N ) {
	const out = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( A[ j * LDA + i ] );
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'dgelqf: 3x5 (M < N)', function t() {

	const tc = _3x5;
	const A = new Float64Array( 3 * 5 );
	A[ 0 * 3 + 0 ] = 2.0;
	A[ 1 * 3 + 0 ] = 1.0;
	A[ 2 * 3 + 0 ] = 3.0;
	A[ 3 * 3 + 0 ] = 1.0;
	A[ 4 * 3 + 0 ] = 4.0;
	A[ 0 * 3 + 1 ] = 1.0;
	A[ 1 * 3 + 1 ] = 4.0;
	A[ 2 * 3 + 1 ] = 2.0;
	A[ 3 * 3 + 1 ] = 3.0;
	A[ 4 * 3 + 1 ] = 1.0;
	A[ 0 * 3 + 2 ] = 3.0;
	A[ 1 * 3 + 2 ] = 2.0;
	A[ 2 * 3 + 2 ] = 5.0;
	A[ 3 * 3 + 2 ] = 2.0;
	A[ 4 * 3 + 2 ] = 3.0;
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 3 * 32 );
	const info = dgelqf(3, 5, A, 1, 3, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 3, 3, 5 ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: 5x3 (M > N)', function t() {

	const tc = _5x3;
	const A = new Float64Array( 5 * 3 );
	A[ 0 * 5 + 0 ] = 2.0;
	A[ 0 * 5 + 1 ] = 1.0;
	A[ 0 * 5 + 2 ] = 3.0;
	A[ 0 * 5 + 3 ] = 1.0;
	A[ 0 * 5 + 4 ] = 2.0;
	A[ 1 * 5 + 0 ] = 1.0;
	A[ 1 * 5 + 1 ] = 4.0;
	A[ 1 * 5 + 2 ] = 2.0;
	A[ 1 * 5 + 3 ] = 3.0;
	A[ 1 * 5 + 4 ] = 1.0;
	A[ 2 * 5 + 0 ] = 3.0;
	A[ 2 * 5 + 1 ] = 2.0;
	A[ 2 * 5 + 2 ] = 5.0;
	A[ 2 * 5 + 3 ] = 1.0;
	A[ 2 * 5 + 4 ] = 4.0;
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 5 * 32 );
	const info = dgelqf(5, 3, A, 1, 5, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 5, 5, 3 ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: 4x4 (square)', function t() {

	const tc = _4x4;
	const A = new Float64Array( 4 * 4 );
	A[ 0 * 4 + 0 ] = 4.0;
	A[ 1 * 4 + 0 ] = 1.0;
	A[ 2 * 4 + 0 ] = 2.0;
	A[ 3 * 4 + 0 ] = 1.0;
	A[ 0 * 4 + 1 ] = 1.0;
	A[ 1 * 4 + 1 ] = 3.0;
	A[ 2 * 4 + 1 ] = 1.0;
	A[ 3 * 4 + 1 ] = 2.0;
	A[ 0 * 4 + 2 ] = 2.0;
	A[ 1 * 4 + 2 ] = 1.0;
	A[ 2 * 4 + 2 ] = 5.0;
	A[ 3 * 4 + 2 ] = 3.0;
	A[ 0 * 4 + 3 ] = 1.0;
	A[ 1 * 4 + 3 ] = 2.0;
	A[ 2 * 4 + 3 ] = 3.0;
	A[ 3 * 4 + 3 ] = 6.0;
	const TAU = new Float64Array( 4 );
	const WORK = new Float64Array( 4 * 32 );
	const info = dgelqf(4, 4, A, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 4, 4, 4 ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: 1x1 (edge case)', function t() {

	const tc = _1x1;
	const A = new Float64Array( 1 );
	A[ 0 ] = 7.0;
	const TAU = new Float64Array( 1 );
	const WORK = new Float64Array( 32 );
	const info = dgelqf(1, 1, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( toArray( A ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: M=0 (quick return)', function t() {

	const A = new Float64Array( 1 );
	const TAU = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dgelqf(0, 5, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
});

test( 'dgelqf: N=0 (quick return)', function t() {

	const A = new Float64Array( 1 );
	const TAU = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dgelqf(3, 0, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
});

test( 'dgelqf: 35x40 (blocked path, NB=32)', function t() {
	let i, j;

	const tc = _35x40;
	const A = new Float64Array( 35 * 40 );
	for ( i = 0; i < 35; i++ ) {
		for ( j = 0; j < 40; j++ ) {
			A[ j * 35 + i ] = 1.0 / ( i + j + 2 );
		}
		A[ i * 35 + i ] = 10.0 + ( i + 1 );
	}
	const TAU = new Float64Array( 35 );
	const WORK = new Float64Array( 35 * 32 );
	const info = dgelqf(35, 40, A, 1, 35, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 35, 35, 40 ), tc.A, 1e-12, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-12, 'TAU' );
});

test( 'dgelqf: 2x6 (wide)', function t() {

	const tc = _2x6;
	const A = new Float64Array( 2 * 6 );
	A[ 0 * 2 + 0 ] = 1.0;
	A[ 1 * 2 + 0 ] = 2.0;
	A[ 2 * 2 + 0 ] = 3.0;
	A[ 3 * 2 + 0 ] = 4.0;
	A[ 4 * 2 + 0 ] = 5.0;
	A[ 5 * 2 + 0 ] = 6.0;
	A[ 0 * 2 + 1 ] = 7.0;
	A[ 1 * 2 + 1 ] = 8.0;
	A[ 2 * 2 + 1 ] = 9.0;
	A[ 3 * 2 + 1 ] = 10.0;
	A[ 4 * 2 + 1 ] = 11.0;
	A[ 5 * 2 + 1 ] = 12.0;
	const TAU = new Float64Array( 2 );
	const WORK = new Float64Array( 2 * 32 );
	const info = dgelqf(2, 6, A, 1, 2, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 2, 2, 6 ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: compact layout (LDA=M, no padding)', function t() {

	const tc = _4x4;
	const A = new Float64Array( 4 * 4 );
	A[ 0 * 4 + 0 ] = 4.0;
	A[ 1 * 4 + 0 ] = 1.0;
	A[ 2 * 4 + 0 ] = 2.0;
	A[ 3 * 4 + 0 ] = 1.0;
	A[ 0 * 4 + 1 ] = 1.0;
	A[ 1 * 4 + 1 ] = 3.0;
	A[ 2 * 4 + 1 ] = 1.0;
	A[ 3 * 4 + 1 ] = 2.0;
	A[ 0 * 4 + 2 ] = 2.0;
	A[ 1 * 4 + 2 ] = 1.0;
	A[ 2 * 4 + 2 ] = 5.0;
	A[ 3 * 4 + 2 ] = 3.0;
	A[ 0 * 4 + 3 ] = 1.0;
	A[ 1 * 4 + 3 ] = 2.0;
	A[ 2 * 4 + 3 ] = 3.0;
	A[ 3 * 4 + 3 ] = 6.0;
	const TAU = new Float64Array( 4 );
	const WORK = new Float64Array( 4 * 32 );
	const info = dgelqf(4, 4, A, 1, 4, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( toArray( A ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
});

test( 'dgelqf: non-zero offset', function t() {

	const A = new Float64Array( 5 + 4 * 2 );
	A[ 5 ] = 4.0;
	A[ 6 ] = 1.0;
	A[ 9 ] = 1.0;
	A[ 10 ] = 3.0;
	const TAU = new Float64Array( 4 );
	const WORK = new Float64Array( 2 * 32 );
	const info = dgelqf(2, 2, A, 1, 4, 5, TAU, 1, 1, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
	assert.ok( !isNaN( TAU[ 1 ] ), 'TAU[1] is a number' );
	assert.ok( !isNaN( TAU[ 2 ] ), 'TAU[2] is a number' );
});

test( 'dgelqf: throws RangeError when WORK is null', function t() {
	assert.throws( function() {
		dgelqf( 3, 5, new Float64Array( 15 ), 1, 3, 0, new Float64Array( 3 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'dgelqf: padded LDA (LDA > M)', function t() {

	const tc = _3x5;
	const A = new Float64Array( 6 * 5 );
	A[ 0 * 6 + 0 ] = 2.0;
	A[ 1 * 6 + 0 ] = 1.0;
	A[ 2 * 6 + 0 ] = 3.0;
	A[ 3 * 6 + 0 ] = 1.0;
	A[ 4 * 6 + 0 ] = 4.0;
	A[ 0 * 6 + 1 ] = 1.0;
	A[ 1 * 6 + 1 ] = 4.0;
	A[ 2 * 6 + 1 ] = 2.0;
	A[ 3 * 6 + 1 ] = 3.0;
	A[ 4 * 6 + 1 ] = 1.0;
	A[ 0 * 6 + 2 ] = 3.0;
	A[ 1 * 6 + 2 ] = 2.0;
	A[ 2 * 6 + 2 ] = 5.0;
	A[ 3 * 6 + 2 ] = 2.0;
	A[ 4 * 6 + 2 ] = 3.0;
	const TAU = new Float64Array( 3 );
	const WORK = new Float64Array( 3 * 32 );
	const info = dgelqf(3, 5, A, 1, 6, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( extractMatrix( A, 6, 3, 5 ), tc.A, 1e-14, 'A' );
	assertArrayClose( toArray( TAU ), tc.TAU, 1e-14, 'TAU' );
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
	const A = new Float64Array( 140 * 140 );
	let i;
	for ( i = 0; i < 140 * 140; i++ ) {
		A[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % 141 === 0 ) ? 4.0 : 0.0 );
	}
	const TAU = new Float64Array( 140 );
	const WORK = new Float64Array( lwork + 3 );
	const info = dgelqf( 140, 140, A, 1, 140, 0, TAU, 1, 0, WORK, 1, 3 );
	assert.strictEqual( info, 0 );
	return {
		'A': A,
		'TAU': TAU
	};
}

test( 'dgelqf: throws RangeError when WORK is one element below max(1,M), 140x140', function t() {
	assert.throws( function throws() {
		dgelqf( 140, 140, new Float64Array( 19600 ), 1, 140, 0, new Float64Array( 140 ), 1, 0, new Float64Array( 140 ), 1, 1 );
	}, RangeError );
});

test( 'dgelqf: WORK of the reference minimum M (unblocked fallback) matches the optimum M*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 );
	assertWorkClose( out.A, opt.A, 1e-12, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});

test( 'dgelqf: WORK of 8*M (shrunk block size NB = 8) matches the optimum M*NB, 140x140', function t() {
	const opt = factor140( 140 * 32 );
	const out = factor140( 140 * 8 );
	assertWorkClose( out.A, opt.A, 1e-12, 'A' );
	assertWorkClose( out.TAU, opt.TAU, 1e-12, 'TAU' );
});


// CROSSOVER (ticket 0049) //

test( 'dgelqf: below the crossover NX = ILAENV(3) = 128 the unblocked code runs at the optimal WORK, leaving WORK past M untouched, 100x100', function t() {
	const M = 100;
	const N = 100;
	const A = new Float64Array( M * N );
	const TAU = new Float64Array( 100 );
	const WORK = new Float64Array( M * 32 );
	let i;
	const Av = A;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] = Math.sin( ( 0.37 * i ) + 1.0 ) + ( ( i % ( 1 * ( M + 1 ) ) === 0 ) ? 4.0 : 0.0 );
	}
	const Wv = WORK;
	for ( i = 0; i < Wv.length; i++ ) {
		Wv[ i ] = NaN;
	}
	const info = dgelqf( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < Av.length; i++ ) {
		assert.ok( Number.isFinite( Av[ i ] ), 'A[' + i + '] is finite' );
	}

	// The reference's unblocked dgelq2 uses only WORK(1:M); the blocked path would write T and the update workspace past it:
	for ( i = 1 * M; i < Wv.length; i++ ) {
		assert.ok( Number.isNaN( Wv[ i ] ), 'WORK[' + i + '] untouched (NaN)' );
	}
});
