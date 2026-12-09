/* eslint-disable max-len, no-restricted-syntax */
import test from 'node:test';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import dlahr2 from './../lib/strided.js';

// FIXTURES //

import basic_6x6_k1_nb2 from './fixtures/basic_6x6_k1_nb2.json' with { type: 'json' };
import _8x8_k1_nb3 from './fixtures/8x8_k1_nb3.json' with { type: 'json' };
import _5x5_k1_nb1 from './fixtures/5x5_k1_nb1.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import _7x7_k2_nb2 from './fixtures/7x7_k2_nb2.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i += 1 ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i += 1 ) {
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

test( 'dlahr2: main export is a function', function t() {
	assert.strictEqual( typeof dlahr2, 'function' );
});

test( 'dlahr2: basic 6x6, K=1, NB=2', function () {

	const tc = basic_6x6_k1_nb2;
	const N = 6;
	const K = 1;
	const NB = 2;
	const LDA = N;
	const LDT = NB;
	const LDY = N;
	const A = new Float64Array([
		2,
		1,
		3,
		1,
		4,
		2,
		1,
		4,
		1,
		2,
		1,
		3,
		3,
		1,
		5,
		1,
		2,
		1,
		1,
		2,
		1,
		6,
		1,
		2,
		4,
		1,
		2,
		1,
		7,
		1,
		2,
		3,
		1,
		2,
		1,
		8
	]);
	const tau = new Float64Array( NB );
	const T = new Float64Array( LDT * NB );
	const Y = new Float64Array( LDY * NB );
	dlahr2( N, K, NB, A, 1, LDA, 0, tau, 1, 0, T, 1, LDT, 0, Y, 1, LDY, 0 );
	assertFixture( toArray( A ), tc.A, 1e-13, 'A' );
	assertFixture( toArray( tau ), tc.TAU, 1e-13, 'TAU' );
	assertFixture( toArray( T ), tc.T, 1e-13, 'T' );
	assertFixture( toArray( Y ), tc.Y, 1e-13, 'Y' );
});

test( 'dlahr2: 8x8, K=1, NB=3', function () {
	let i;

	const tc = _8x8_k1_nb3;
	const N = 8;
	const K = 1;
	const NB = 3;
	const LDA = N;
	const LDT = NB;
	const LDY = N;
	const A = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) {
		A[ i * N + i ] = i + 2;
	}
	A[1] = 1.0;
	A[2] = 2.0;
	A[3] = 0.5;
	A[8] = 1.5;
	A[9] = 1.0;
	A[10] = 0.5;
	A[16] = 2.0;
	A[17] = 0.5;
	A[18] = 1.0;
	A[24] = 1.0;
	A[25] = 0.5;
	A[26] = 2.0;
	A[32] = 0.5;
	A[33] = 1.0;
	A[34] = 0.5;
	A[40] = 2.0;
	A[41] = 0.5;
	A[42] = 1.0;
	A[48] = 1.0;
	A[49] = 2.0;
	A[50] = 0.5;
	A[4] = 1.0;
	A[5] = 0.5;
	A[6] = 2.0;
	A[7] = 1.0;
	const tau = new Float64Array( NB );
	const T = new Float64Array( LDT * NB );
	const Y = new Float64Array( LDY * NB );
	dlahr2( N, K, NB, A, 1, LDA, 0, tau, 1, 0, T, 1, LDT, 0, Y, 1, LDY, 0 );
	assertFixture( toArray( A ), tc.A, 1e-13, 'A' );
	assertFixture( toArray( tau ), tc.TAU, 1e-13, 'TAU' );
	assertFixture( toArray( T ), tc.T, 1e-13, 'T' );
	assertFixture( toArray( Y ), tc.Y, 1e-13, 'Y' );
});

test( 'dlahr2: 5x5, K=1, NB=1 (single column)', function () {

	const tc = _5x5_k1_nb1;
	const N = 5;
	const K = 1;
	const NB = 1;
	const LDA = N;
	const LDT = NB;
	const LDY = N;
	const A = new Float64Array([
		1,
		6,
		11,
		16,
		21,
		2,
		7,
		12,
		17,
		22,
		3,
		8,
		13,
		18,
		23,
		4,
		9,
		14,
		19,
		24,
		5,
		10,
		15,
		20,
		25
	]);
	const tau = new Float64Array( NB );
	const T = new Float64Array( LDT * NB );
	const Y = new Float64Array( LDY * NB );
	dlahr2( N, K, NB, A, 1, LDA, 0, tau, 1, 0, T, 1, LDT, 0, Y, 1, LDY, 0 );
	assertFixture( toArray( A ), tc.A, 1e-13, 'A' );
	assertFixture( toArray( tau ), tc.TAU, 1e-13, 'TAU' );
	assertFixture( toArray( T ), tc.T, 1e-13, 'T' );
	assertFixture( toArray( Y ), tc.Y, 1e-13, 'Y' );
});

test( 'dlahr2: N=1 (quick return)', function () {
	const tau = new Float64Array([ 99.0 ]);
	const tc = n_one;
	const A = new Float64Array([ 5.0 ]);
	const T = new Float64Array([ 99.0 ]);
	const Y = new Float64Array([ 99.0 ]);
	dlahr2( 1, 1, 1, A, 1, 1, 0, tau, 1, 0, T, 1, 1, 0, Y, 1, 1, 0 );
	assertFixture( toArray( A ), tc.A, 1e-14, 'A' );

	// tau should be unchanged since quick return
	assert.equal( tau[0], 99.0, 'tau unchanged' );
});

test( 'dlahr2: 7x7, K=2, NB=2 (non-unit K offset)', function () {
	let i;

	const tc = _7x7_k2_nb2;
	const N = 7;
	const K = 2;
	const NB = 2;
	const LDA = N;
	const LDT = NB;
	const LDY = N;
	const A = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) {
		A[ i * N + i ] = ( i + 1 ) * 2;
	}
	A[1] = 1.0;
	A[2] = 2.0;
	A[3] = 0.5;
	A[4] = 1.0;
	A[8] = 1.5;
	A[9] = 1.0;
	A[10] = 0.5;
	A[11] = 2.0;
	A[15] = 2.0;
	A[16] = 0.5;
	A[17] = 1.0;
	A[18] = 0.5;
	A[22] = 1.0;
	A[23] = 0.5;
	A[24] = 2.0;
	A[25] = 1.0;
	A[29] = 0.5;
	A[30] = 1.0;
	A[31] = 0.5;
	A[32] = 2.0;
	A[36] = 2.0;
	A[37] = 0.5;
	A[38] = 1.0;
	A[39] = 0.5;
	A[43] = 1.0;
	A[44] = 2.0;
	A[45] = 0.5;
	A[46] = 1.0;
	A[5] = 0.5;
	A[6] = 1.0;
	A[12] = 2.0;
	A[13] = 0.5;
	A[19] = 1.0;
	A[20] = 2.0;
	A[26] = 0.5;
	A[27] = 1.0;
	A[33] = 2.0;
	A[34] = 0.5;
	A[40] = 1.0;
	A[41] = 2.0;
	A[47] = 0.5;
	A[48] = 1.0;
	const tau = new Float64Array( NB );
	const T = new Float64Array( LDT * NB );
	const Y = new Float64Array( LDY * NB );
	dlahr2( N, K, NB, A, 1, LDA, 0, tau, 1, 0, T, 1, LDT, 0, Y, 1, LDY, 0 );
	assertFixture( toArray( A ), tc.A, 1e-13, 'A' );
	assertFixture( toArray( tau ), tc.TAU, 1e-13, 'TAU' );
	assertFixture( toArray( T ), tc.T, 1e-13, 'T' );
	assertFixture( toArray( Y ), tc.Y, 1e-13, 'Y' );
});
