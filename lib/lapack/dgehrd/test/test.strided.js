/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import dgehrd from './../lib/strided.js';

// FIXTURES //

import _4x4_full from './fixtures/4x4_full.json' with { type: 'json' };
import _5x5_full from './fixtures/5x5_full.json' with { type: 'json' };
import _4x4_partial_ilo2_ihi3 from './fixtures/4x4_partial_ilo2_ihi3.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import n_two from './fixtures/n_two.json' with { type: 'json' };
import _35x35_blocked from './fixtures/35x35_blocked.json' with { type: 'json' };
import ilo_eq_ihi from './fixtures/ilo_eq_ihi.json' with { type: 'json' };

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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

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
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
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

test( 'dgehrd: main export is a function', function t() {
	assert.strictEqual( typeof dgehrd, 'function' );
});

test( 'dgehrd: 4x4 full range (unblocked path)', function t() {

	const tc = _4x4_full;
	const N = 4;
	const A = new Float64Array([
		1,
		5,
		9,
		13,
		2,
		6,
		10,
		14,
		3,
		7,
		11,
		15,
		4,
		8,
		12,
		16
	]);
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( 5000 );
	const info = dgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-10, 'A' );
	assertFixture( toArray( TAU ), tc.TAU, 1e-10, 'TAU' );
});

test( 'dgehrd: 5x5 full range', function t() {

	const tc = _5x5_full;
	const N = 5;
	const A = new Float64Array([
		2,
		1,
		3,
		1,
		4,
		1,
		4,
		1,
		2,
		1,
		3,
		1,
		5,
		1,
		2,
		1,
		2,
		1,
		6,
		1,
		4,
		1,
		2,
		1,
		7
	]);
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( 5000 );
	const info = dgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-10, 'A' );
	assertFixture( toArray( TAU ), tc.TAU, 1e-10, 'TAU' );
});

test( 'dgehrd: 4x4 partial range (ilo=1, ihi=2)', function t() {

	const tc = _4x4_partial_ilo2_ihi3;
	const N = 4;
	const A = new Float64Array([
		1,
		0,
		0,
		0,
		2,
		5,
		8,
		0,
		3,
		6,
		9,
		0,
		4,
		7,
		10,
		11
	]);
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( 5000 );
	const info = dgehrd( N, 1, 2, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-10, 'A' );
	assertFixture( toArray( TAU ), tc.TAU, 1e-10, 'TAU' );
});

test( 'dgehrd: N=1 (quick return)', function t() {

	const tc = n_one;
	const A = new Float64Array( [ 42.0 ] );
	const TAU = new Float64Array( 0 );
	const WORK = new Float64Array( 10 );
	const info = dgehrd( 1, 0, 0, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertClose( A[ 0 ], tc.A[ 0 ], 1e-14, 'A[0]' );
});

test( 'dgehrd: N=2', function t() {

	const tc = n_two;
	const A = new Float64Array( [ 3, 4, 1, 2 ] );
	const TAU = new Float64Array( 1 );
	const WORK = new Float64Array( 10 );
	const info = dgehrd( 2, 0, 1, A, 1, 2, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-10, 'A' );
	assertFixture( toArray( TAU ), tc.TAU, 1e-10, 'TAU' );
});

test( 'dgehrd: 35x35 (below ILAENV\'s crossover NX = 128, so unblocked as in the reference)', function t() {
	let i, j;

	const tc = _35x35_blocked;
	const N = 35;
	const A = new Float64Array( N * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i === j ) {
				A[ j * N + i ] = N + i + 1;
			} else {
				A[ j * N + i ] = 1.0 / ( 1 + Math.abs( i - j ) );
			}
		}
	}
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( 5000 );
	const info = dgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-8, 'A' );
	assertFixture( toArray( TAU ), tc.TAU, 1e-8, 'TAU' );
});

test( 'dgehrd: ILO=IHI (nothing to reduce)', function t() {

	const tc = ilo_eq_ihi;
	const N = 4;
	const A = new Float64Array([
		1,
		0,
		0,
		0,
		2,
		5,
		0,
		0,
		3,
		6,
		9,
		0,
		4,
		7,
		10,
		11
	]);
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( 5000 );
	const info = dgehrd( N, 1, 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, tc.INFO );
	assertFixture( toArray( A ), tc.A, 1e-10, 'A' );
});

test( 'dgehrd: N=0 (quick return, ilo=0, ihi=-1) returns 0 and leaves A, TAU and WORK untouched', function t() {
	const A = new Float64Array( [ NaN ] );
	const TAU = new Float64Array( [ NaN ] );
	const WORK = new Float64Array( [ NaN ] );
	const info = dgehrd( 0, 0, -1, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'returns expected value' );
	assert.ok( Number.isNaN( A[ 0 ] ), 'A untouched' );
	assert.ok( Number.isNaN( TAU[ 0 ] ), 'TAU untouched' );
	assert.ok( Number.isNaN( WORK[ 0 ] ), 'WORK untouched' );
});

/**
* Runs dgehrd on a deterministic N-by-N matrix with a workspace of the given length.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} lwork - workspace length
* @returns {Object} factored `A` and `TAU`
*/
function runN( N, lwork ) {
	const A = new Float64Array( N * N );
	const TAU = new Float64Array( N - 1 );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i ] = Math.sin( ( 0.37 * i * i ) + 1.3 );
	}
	const info = dgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, new Float64Array( lwork ), 1, 0 );
	assert.equal( info, 0, 'info' );
	return {
		'A': toArray( A ),
		'TAU': toArray( TAU )
	};
}

test( 'dgehrd: N=140 with WORK of the reference minimum max(1,N) matches the optimum (unblocked fallback)', function t() {
	const N = 140;
	const opt = runN( N, ( N * 32 ) + 4160 );
	const lo = runN( N, N );

	// The unblocked path and the blocked one (NB = 32) round differently.
	assertArrayClose( lo.A, opt.A, 1e-12, 'A' );
	assertArrayClose( lo.TAU, opt.TAU, 1e-12, 'TAU' );
});

test( 'dgehrd: N=160 with WORK for a shrunk block size NB=8 matches the optimum', function t() {
	const N = 160;
	const opt = runN( N, ( N * 32 ) + 4160 );
	const mid = runN( N, ( N * 8 ) + 4160 );

	// The entries of H are sensitive at this size: the unblocked, NB=8 and NB=32 paths differ by rounding amplified by the conditioning.
	assertArrayClose( mid.A, opt.A, 1e-8, 'A' );
	assertArrayClose( mid.TAU, opt.TAU, 1e-8, 'TAU' );
});

test( 'dgehrd: throws when WORK is one element below the minimum max(1,N)', function t() {
	const N = 70;
	assert.throws( function throws() {
		dgehrd( N, 0, N - 1, new Float64Array( N * N ), 1, N, 0, new Float64Array( N - 1 ), 1, 0, new Float64Array( N - 1 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dgehrd( N, 0, N - 1, new Float64Array( N * N ), 1, N, 0, new Float64Array( N - 1 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'dgehrd: N=40 (between the old crossover 32 and ILAENV\'s NX = 128) runs unblocked, as the reference does, leaving WORK past N untouched', function t() {
	const N = 40;
	const lwork = ( N * 32 ) + 4160;
	const A = new Float64Array( N * N );
	const TAU = new Float64Array( N - 1 );
	const WORK = new Float64Array( lwork );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i ] = Math.sin( ( 0.37 * i * i ) + 1.3 );
	}
	WORK.fill( NaN );
	dgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	for ( i = N; i < lwork; i++ ) {
		assert.ok( Number.isNaN( WORK[ i ] ), 'WORK[' + i + '] untouched' );
	}
});
