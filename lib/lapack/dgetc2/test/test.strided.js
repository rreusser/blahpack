/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgetc2 from './../lib/strided.js';

// FIXTURES //

import basic_2x2 from './fixtures/basic_2x2.json' with { type: 'json' };
import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import basic_4x4 from './fixtures/basic_4x4.json' with { type: 'json' };
import n_equals_1 from './fixtures/n_equals_1.json' with { type: 'json' };
import near_singular from './fixtures/near_singular.json' with { type: 'json' };
import pivot_tie_3x3 from './fixtures/pivot_tie_3x3.json' with { type: 'json' };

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

// TESTS //

test( 'dgetc2: basic 2x2', function t() {
	let i;

	const tc = basic_2x2;
	const A = new Float64Array( [ 1.0, 3.0, 2.0, 4.0 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = dgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});

test( 'dgetc2: basic 3x3', function t() {
	let i;

	const tc = basic_3x3;
	const A = new Float64Array([
		1.0,
		4.0,
		7.0,
		2.0,
		5.0,
		8.0,
		3.0,
		6.0,
		10.0
	]);
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	const info = dgetc2( 3, A, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 3; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});

test( 'dgetc2: basic 4x4 with complete pivoting', function t() {
	let i;

	const tc = basic_4x4;
	const A = new Float64Array([
		0.1,
		0.4,
		0.8,
		1.2,
		0.2,
		0.5,
		0.9,
		1.3,
		0.3,
		0.6,
		1.0,
		1.4,
		10.0,
		0.7,
		1.1,
		1.5
	]);
	const IPIV = new Int32Array( 4 );
	const JPIV = new Int32Array( 4 );
	const info = dgetc2( 4, A, 1, 4, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});

test( 'dgetc2: N=1', function t() {

	const tc = n_equals_1;
	const A = new Float64Array( [ 5.0 ] );
	const IPIV = new Int32Array( 1 );
	const JPIV = new Int32Array( 1 );
	const info = dgetc2( 1, A, 1, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
	assert.strictEqual( JPIV[ 0 ], tc.jpiv[ 0 ] - 1, 'jpiv[0]' );
});

test( 'dgetc2: near-singular', function t() {
	let i;

	const tc = near_singular;
	const A = new Float64Array( [ 1e-200, 1.0, 1.0, 1.0 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = dgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});

test( 'dgetc2: N=0', function t() {

	const A = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const JPIV = new Int32Array( 1 );
	const info = dgetc2( 0, A, 1, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'dgetc2: pivot tie resolves column by column (LAPACK 3.12.1)', function t() {
	let i;

	const tc = pivot_tie_3x3;

	// |A(0,2)| = |A(2,0)| = 9; the column-major scan picks A(0,2) = 9:
	const A = new Float64Array( [ 1.0, 3.0, -9.0, 2.0, 4.0, 6.0, 9.0, 5.0, 7.0 ] );
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	const info = dgetc2( 3, A, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( IPIV[ 0 ], 0, 'first pivot row' );
	assert.strictEqual( JPIV[ 0 ], 2, 'first pivot column' );
	assertArrayClose( Array.prototype.slice.call( A ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 3; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});

test( 'dgetc2: the pivot search reads no column past N-1 (huge values just past the matrix)', function t() {
	let i;

	const tc = basic_2x2;

	// The 2x2 matrix of 'basic 2x2', followed by a third column of huge values
	// That is not part of the matrix and must be neither read nor written:
	const A = new Float64Array( [ 1.0, 3.0, 2.0, 4.0, 1.0e300, 1.0e300 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = dgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.prototype.slice.call( A, 0, 4 ), tc.A, 1e-14, 'A' );
	assert.deepStrictEqual( Array.prototype.slice.call( A, 4 ), [ 1.0e300, 1.0e300 ], 'padding' ); // eslint-disable-line max-len
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
});
