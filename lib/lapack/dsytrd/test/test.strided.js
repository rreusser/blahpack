/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsytrd from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import n_one_lower from './fixtures/n_one_lower.json' with { type: 'json' };
import upper_35x35 from './fixtures/upper_35x35.json' with { type: 'json' };
import lower_35x35 from './fixtures/lower_35x35.json' with { type: 'json' };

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
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* The 35x35 cases take the blocked path: in the default mode dlarfg's dnrm2 and the trailing update's dsyr2k
* (trans = 'no-transpose') keep their own summation orders (ticket 0133), so entries at rounding level differ from
* the reference.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {number} tol - normwise tolerance (default mode), relative to the array's largest |expected|
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	let scale;
	let i;
	if ( EXACT ) {
		assertArrayEqual( actual, expected, msg );
		return;
	}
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
* Build the 4x4 SPD test matrix in column-major order.
*/
function matrix4x4() {
	// 4x4 symmetric:
	//  4  1  2  1
	//  1  5  1  2
	//  2  1  6  1
	//  1  2  1  7
	const A = new Float64Array( 16 );
	A[ 0 ] = 4.0; A[ 1 ] = 1.0; A[ 2 ] = 2.0; A[ 3 ] = 1.0;
	A[ 4 ] = 1.0; A[ 5 ] = 5.0; A[ 6 ] = 1.0; A[ 7 ] = 2.0;
	A[ 8 ] = 2.0; A[ 9 ] = 1.0; A[ 10 ] = 6.0; A[ 11 ] = 1.0;
	A[ 12 ] = 1.0; A[ 13 ] = 2.0; A[ 14 ] = 1.0; A[ 15 ] = 7.0;
	return A;
}

/**
* Build the 35x35 test matrix (same as Fortran test).
*/
function matrix35x35() {
	const A = new Float64Array( 35 * 35 );
	let i, j;
	for ( j = 0; j < 35; j++ ) {
		for ( i = 0; i < 35; i++ ) {
			if ( i === j ) {
				A[ i + j * 35 ] = ( i + 1 ) + 35.0;
			} else {
				A[ i + j * 35 ] = 0.1 * ( ( ( i + 1 ) * ( j + 1 ) + ( i + 1 ) + ( j + 1 ) ) % 7 ) / 7.0; // eslint-disable-line max-len
			}
		}
	}
	// Ensure symmetric (upper triangle mirrors lower)
	for ( j = 0; j < 35; j++ ) {
		for ( i = j + 1; i < 35; i++ ) {
			A[ i + j * 35 ] = A[ j + i * 35 ];
		}
	}
	return A;
}

/**
* Extract d (diagonal), e (off-diagonal), tau arrays from dsytrd results.
*/
function extractResults( N, d, e, TAU ) {
	return {
		'd': Array.prototype.slice.call( d, 0, N ),
		'e': Array.prototype.slice.call( e, 0, N - 1 ),
		'tau': Array.prototype.slice.call( TAU, 0, N - 1 )
	};
}

// TESTS //

test( 'dsytrd: upper_4x4 (unblocked path)', function t() {

	const tc = upper_4x4;
	const TAU = new Float64Array( 3 );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const A = matrix4x4();
	const info = dsytrd('upper', 4, A, 1, 4, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 4 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	const res = extractResults( 4, d, e, TAU );
	assertArrayEqual( res.d, tc.d, 'd' );
	assertArrayEqual( res.e, tc.e, 'e' );
	assertArrayEqual( res.tau, tc.tau, 'tau' );
});

test( 'dsytrd: lower_4x4 (unblocked path)', function t() {

	const tc = lower_4x4;
	const TAU = new Float64Array( 3 );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const A = matrix4x4();
	const info = dsytrd('lower', 4, A, 1, 4, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 4 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	const res = extractResults( 4, d, e, TAU );
	assertArrayEqual( res.d, tc.d, 'd' );
	assertArrayEqual( res.e, tc.e, 'e' );
	assertArrayEqual( res.tau, tc.tau, 'tau' );
});

test( 'dsytrd: n_one_upper', function t() {

	const tc = n_one_upper;
	const TAU = new Float64Array( 1 );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const A = new Float64Array( [ 3.0 ] );
	const info = dsytrd('upper', 1, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 1 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( d[ 0 ], tc.d1, 1e-14, 'd1' );
});

test( 'dsytrd: n_one_lower', function t() {

	const tc = n_one_lower;
	const TAU = new Float64Array( 1 );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const A = new Float64Array( [ 5.0 ] );
	const info = dsytrd('lower', 1, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 1 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assertClose( d[ 0 ], tc.d1, 1e-14, 'd1' );
});

test( 'dsytrd: n_zero', function t() {

	const A = new Float64Array( 1 );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const TAU = new Float64Array( 1 );
	const info = dsytrd('upper', 0, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 0 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dsytrd: upper_35x35 (blocked path)', function t() {

	const tc = upper_35x35;
	const TAU = new Float64Array( 34 );
	const d = new Float64Array( 35 );
	const e = new Float64Array( 34 );
	const A = matrix35x35();
	const info = dsytrd('upper', 35, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 35 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	const res = extractResults( 35, d, e, TAU );
	assertFixture( res.d, tc.d, 1e-12, 'd' );
	assertFixture( res.e, tc.e, 1e-12, 'e' );
	assertFixture( res.tau, tc.tau, 1e-12, 'tau' );
});

test( 'dsytrd: lower_35x35 (blocked path)', function t() {

	const tc = lower_35x35;
	const TAU = new Float64Array( 34 );
	const d = new Float64Array( 35 );
	const e = new Float64Array( 34 );
	const A = matrix35x35();
	const info = dsytrd('lower', 35, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, 35 * 32 ) ), 1, 0 );
	assert.equal( info, 0, 'info' );
	const res = extractResults( 35, d, e, TAU );
	assertFixture( res.d, tc.d, 1e-12, 'd' );
	assertFixture( res.e, tc.e, 1e-12, 'e' );
	assertFixture( res.tau, tc.tau, 1e-12, 'tau' );
});
