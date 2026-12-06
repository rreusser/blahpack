/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgetc2 from './../lib/strided.js';

// VARIABLES //

// FIXTURES //

import basic_2x2 from './fixtures/basic_2x2.json' with { type: 'json' };
import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import basic_4x4 from './fixtures/basic_4x4.json' with { type: 'json' };
import n_equals_1 from './fixtures/n_equals_1.json' with { type: 'json' };
import near_singular from './fixtures/near_singular.json' with { type: 'json' };
import pivot_tie_3x3 from './fixtures/pivot_tie_3x3.json' with { type: 'json' };
import complex_modulus_singular from './fixtures/complex_modulus_singular.json' with { type: 'json' };
import negcone_signed_zero from './fixtures/negcone_signed_zero.json' with { type: 'json' };
import threshold_n1 from './fixtures/threshold_n1.json' with { type: 'json' };
import threshold_smin from './fixtures/threshold_smin.json' with { type: 'json' };

// FUNCTIONS //

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} plain array
*/
function toArray( arr ) {
	let i;
	const out = [];
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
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

test( 'zgetc2 is a function', function t() {
	assert.strictEqual( typeof zgetc2, 'function' );
} );

test( 'zgetc2: basic 2x2', function t() {
	let i;

	const tc = basic_2x2;
	const A = new Complex128Array( [ 1.0, 2.0, 5.0, 6.0, 3.0, 4.0, 7.0, 8.0 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );

test( 'zgetc2: basic 3x3', function t() {
	let i;

	const tc = basic_3x3;
	const A = new Complex128Array( [ 1.0, 0.5, 4.0, 2.0, 7.0, 1.0, 2.0, 1.0, 5.0, 0.0, 8.0, 3.0, 0.5, 3.0, 6.0, 1.5, 10.0, 2.0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	const info = zgetc2( 3, A, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 3; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );

test( 'zgetc2: basic 4x4 with complete pivoting', function t() {
	let i;

	const tc = basic_4x4;
	const A = new Complex128Array( [ 0.1, 0.2, 0.7, 0.8, 1.5, 1.6, 2.3, 2.4, 0.3, 0.4, 0.9, 1.0, 1.7, 1.8, 2.5, 2.6, 0.5, 0.6, 1.1, 1.2, 1.9, 2.0, 2.7, 2.8, 10.0, 1.0, 1.3, 1.4, 2.1, 2.2, 2.9, 3.0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( 4 );
	const JPIV = new Int32Array( 4 );
	const info = zgetc2( 4, A, 1, 4, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );

test( 'zgetc2: N=1', function t() {

	const tc = n_equals_1;
	const A = new Complex128Array( [ 5.0, 3.0 ] );
	const IPIV = new Int32Array( 1 );
	const JPIV = new Int32Array( 1 );
	const info = zgetc2( 1, A, 1, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
	assert.strictEqual( JPIV[ 0 ], tc.jpiv[ 0 ] - 1, 'jpiv[0]' );
} );

test( 'zgetc2: near-singular', function t() {
	let i;

	const tc = near_singular;
	const A = new Complex128Array( [ 1e-200, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );

test( 'zgetc2: N=1 near-singular', function t() {

	const A = new Complex128Array( [ 1e-320, 1e-320 ] );
	const IPIV = new Int32Array( 1 );
	const JPIV = new Int32Array( 1 );
	const info = zgetc2( 1, A, 1, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, 1, 'info reports near-singular' );
	assert.ok( Av[ 0 ] > 0.0, 'diagonal replaced with SMLNUM' );
	assert.strictEqual( Av[ 1 ], 0.0, 'imaginary part zeroed' );
	assert.strictEqual( IPIV[ 0 ], 0, 'ipiv[0]' );
	assert.strictEqual( JPIV[ 0 ], 0, 'jpiv[0]' );
} );

test( 'zgetc2: 2x2 with small last diagonal (info > 0)', function t() {

	const A = new Complex128Array( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0 + 1e-320, 0.0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.ok( info > 0, 'info reports near-singular last diagonal' );
} );

test( 'zgetc2: N=0 quick return', function t() {

	const A = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const JPIV = new Int32Array( 1 );
	const info = zgetc2( 0, A, 1, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
} );

test( 'zgetc2: pivot tie resolves column by column (LAPACK 3.12.1)', function t() {
	let i;

	const tc = pivot_tie_3x3;

	// |A(0,2)| = |3+4i| = |A(2,0)| = |-5i| = 5; the column-major scan picks A(0,2):
	const A = new Complex128Array( [ 1.0, 0.0, 1.0, 1.0, 0.0, -5.0, 2.0, 1.0, 2.0, -1.0, 3.0, 1.0, 3.0, 4.0, 1.0, 2.0, 2.0, 2.0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	const info = zgetc2( 3, A, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( IPIV[ 0 ], 0, 'first pivot row' );
	assert.strictEqual( JPIV[ 0 ], 2, 'first pivot column' );
	assertArrayClose( toArray( Av ), tc.A, 1e-14, 'A' );
	for ( i = 0; i < 3; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );

test( 'zgetc2: the pivot search reads no column past N-1 (huge values just past the matrix)', function t() {
	let i;

	const tc = basic_2x2;

	// The 2x2 matrix of 'basic 2x2', followed by a third column of huge values
	// That is not part of the matrix and must be neither read nor written:
	const A = new Complex128Array( [ 1.0, 2.0, 5.0, 6.0, 3.0, 4.0, 7.0, 8.0, 1.0e300, 1.0e300, 1.0e300, 1.0e300 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const Av = toArray( reinterpret( A, 0 ) );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Av.slice( 0, 8 ), tc.A, 1e-14, 'A' );
	assert.deepStrictEqual( Av.slice( 8 ), [ 1.0e300, 1.0e300, 1.0e300, 1.0e300 ], 'padding' ); // eslint-disable-line max-len
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
		assert.strictEqual( JPIV[ i ], tc.jpiv[ i ] - 1, 'jpiv[' + i + ']' );
	}
} );


// COMPLEX MODULUS (ticket 0146) //

test( 'zgetc2: XMAX = ABS( A(IP,JP) ) and the SMIN = EPS*XMAX it sets match the reference bit for bit (complex ABS is hypot)', function t() {
	const tc = complex_modulus_singular;
	const A = new Complex128Array( [ 0.6, 0.7, 0.6, 0.7, 0.6, 0.7, 0.6, 0.7 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( A, 0 ) ), tc.A, 'A' );
} );


test( 'zgetc2: a pivot whose modulus equals SMLNUM (N = 1) or SMIN is not below it and is kept, as in the reference', function t() {
	let A = new Complex128Array( threshold_n1.a_in );
	let info = zgetc2( 1, A, 1, 1, 0, new Int32Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.strictEqual( info, threshold_n1.info, 'info (N = 1)' );
	assert.deepStrictEqual( toArray( reinterpret( A, 0 ) ), threshold_n1.A, 'A (N = 1)' );

	A = new Complex128Array( threshold_smin.a_in );
	info = zgetc2( 2, A, 1, 2, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	assert.strictEqual( info, threshold_smin.info, 'info (N = 2)' );
	assert.deepStrictEqual( toArray( reinterpret( A, 0 ) ), threshold_smin.A, 'A (N = 2)' );
} );


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zgetc2: ZGERU\'s alpha -DCMPLX( ONE ) is (-1, -0), so the updated entry keeps the reference\'s +0 imaginary part', function t() {
	const tc = negcone_signed_zero;
	const A = new Complex128Array( [ 2.0, 0.0, 0.5, -0.0, 2.0, 0.0, -1.0, 0.0 ] );
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	const info = zgetc2( 2, A, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( A, 0 ) ), tc.A, 'A' );
} );
