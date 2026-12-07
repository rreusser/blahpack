/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqsy from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_equilibrate from './fixtures/upper_equilibrate.json' with { type: 'json' };
import lower_equilibrate from './fixtures/lower_equilibrate.json' with { type: 'json' };
import no_equilibrate from './fixtures/no_equilibrate.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import small_amax from './fixtures/small_amax.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };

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
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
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

test( 'zlaqsy: upper_equilibrate', function t() {

	const tc = upper_equilibrate;
	const A = new Complex128Array([
		4.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.5,
		9.0,
		2.0,
		0.0,
		0.0,
		0.5,
		0.25,
		2.0,
		1.0,
		16.0,
		3.0
	]);
	const s = new Float64Array( [ 0.5, 1.0/3.0, 0.25 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 3, A, 1, 3, 0, s, 1, 0, 0.05, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	const view = reinterpret( A, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
});

test( 'zlaqsy: lower_equilibrate', function t() {

	const tc = lower_equilibrate;
	const A = new Complex128Array([
		4.0,
		1.0,
		1.0,
		0.5,
		0.5,
		0.25,
		0.0,
		0.0,
		9.0,
		2.0,
		2.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		16.0,
		3.0
	]);
	const s = new Float64Array( [ 0.5, 1.0/3.0, 0.25 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'lower', 3, A, 1, 3, 0, s, 1, 0, 0.05, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	const view = reinterpret( A, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
});

test( 'zlaqsy: no_equilibrate', function t() {

	const tc = no_equilibrate;
	const A = new Complex128Array([
		4.0,
		1.0,
		1.0,
		0.5,
		0.5,
		0.25,
		1.0,
		0.5,
		9.0,
		2.0,
		2.0,
		1.0,
		0.5,
		0.25,
		2.0,
		1.0,
		16.0,
		3.0
	]);
	const s = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 3, A, 1, 3, 0, s, 1, 0, 0.5, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	const view = reinterpret( A, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
});

test( 'zlaqsy: n_zero', function t() {

	const A = new Complex128Array( 1 );
	const s = new Float64Array( 1 );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 0, A, 1, 1, 0, s, 1, 0, 1.0, 1.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
});

test( 'zlaqsy: n_one_upper', function t() {

	const tc = n_one_upper;
	const A = new Complex128Array( [ 100.0, 50.0 ] );
	const s = new Float64Array( [ 0.1 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 1, A, 1, 1, 0, s, 1, 0, 0.01, 100.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	const view = reinterpret( A, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
});

test( 'zlaqsy: small_amax', function t() {

	const tc = small_amax;
	const A = new Complex128Array([
		1e-300,
		2e-300,
		0.0,
		0.0,
		0.0,
		0.0,
		1e-300,
		3e-300
	]);
	const s = new Float64Array( [ 1e150, 1e150 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 2, A, 1, 2, 0, s, 1, 0, 1.0, 1e-300, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	const view = reinterpret( A, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
});

test( 'zlaqsy: amax just above SMALL skips scaling (ticket 0089)', function t() {
	// Reference: SMALL = DLAMCH('Safe minimum') / DLAMCH('Precision'), LARGE = 1/SMALL.
	// SMALL = 2^-1022 / 2^-52 = 2^-970 <= amax = 1.5*2^-970 < 2^-969,
	// Where 2^-969 is the SMALL DLAMCH('E') would give. With scond 1.0 (>= THRESH),
	// The reference leaves A untouched and returns 'none'; DLAMCH('E') would scale ('yes').
	const amax = Math.pow( 2.0, -970 ) * 1.5;
	const A = new Complex128Array( [ 3.0, 2.0 ] );
	const s = new Float64Array( [ 2.0 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 1, A, 1, 1, 0, s, 1, 0, 1.0, amax, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	assert.deepEqual( Array.from( reinterpret( A, 0 ) ), [ 3.0, 2.0 ], 'A unchanged' );
});

test( 'zlaqsy: amax just below LARGE skips scaling (ticket 0089)', function t() {
	// Reference: SMALL = DLAMCH('Safe minimum') / DLAMCH('Precision'), LARGE = 1/SMALL.
	// LARGE = 1/SMALL = 2^970 >= amax = 1.5*2^969 > 2^969,
	// Where 2^969 is the LARGE DLAMCH('E') would give. With scond 1.0 (>= THRESH),
	// The reference leaves A untouched and returns 'none'; DLAMCH('E') would scale ('yes').
	const amax = Math.pow( 2.0, 969 ) * 1.5;
	const A = new Complex128Array( [ 3.0, 2.0 ] );
	const s = new Float64Array( [ 2.0 ] );
	const equed = [ '' ];
	const out = zlaqsy( 'upper', 1, A, 1, 1, 0, s, 1, 0, 1.0, amax, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	assert.deepEqual( Array.from( reinterpret( A, 0 ) ), [ 3.0, 2.0 ], 'A unchanged' );
});

test( 'zlaqsy: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// Entries cycle through ( 1, -0 ), ( -0, -0 ), ( -0, 1 ), ( -1, -0 ), ( 2, -3 ), ( -0, -2 ): gfortran scales each by the complex ( s, +0 ).
	const Z = [ 1, -0, -0, -0, -0, 1, -1, -0, 2, -3, -0, -2 ];
	const s = new Float64Array( [ 0.5, 4.0, 2.0 ] );
	const equed = [ '' ];
	let A;
	let k;

	A = new Complex128Array( 9 );
	for ( k = 0; k < 18; k++ ) {
		reinterpret( A, 0 )[ k ] = Z[ k % 12 ];
	}
	zlaqsy( 'upper', 3, A, 1, 3, 0, s, 1, 0, 0.01, 5.0, equed );
	assert.equal( equed[ 0 ], 'yes' );
	assertReference( reinterpret( A, 0 ), signed_zeros.a_upper, 'a_upper' );

	A = new Complex128Array( 9 );
	for ( k = 0; k < 18; k++ ) {
		reinterpret( A, 0 )[ k ] = Z[ k % 12 ];
	}
	zlaqsy( 'lower', 3, A, 1, 3, 0, s, 1, 0, 0.01, 5.0, equed );
	assert.equal( equed[ 0 ], 'yes' );
	assertReference( reinterpret( A, 0 ), signed_zeros.a_lower, 'a_lower' );
});
