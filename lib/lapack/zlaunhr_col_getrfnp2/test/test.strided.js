/* eslint-disable no-restricted-syntax, camelcase, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaunhr_col_getrfnp2 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlaunhr_col_getrfnp2.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Finds a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Asserts two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual values
* @param {*} expected - expected values
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Builds a Complex128Array from an interleaved real/imag flat array.
*
* @private
* @param {Array<number>} flat - interleaved values
* @returns {Complex128Array} complex array
*/
function fromInterleaved( flat ) {
	let i;
	const c = new Complex128Array( flat.length / 2 );
	const v = reinterpret( c, 0 );
	for ( i = 0; i < flat.length; i++ ) {
		v[ i ] = flat[ i ];
	}
	return c;
}


/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Returns the IEEE 754 bit pattern of a double as 16 hex digits.
*
* @private
* @param {number} x - value
* @returns {string} hex digits
*/
function toHex( x ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setFloat64( 0, x );
	return v.getBigUint64( 0 ).toString( 16 ).toUpperCase().padStart( 16, '0' );
}

/**
* Asserts that every element of an array matches a fixture's hex bit patterns bit for bit.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} bits - expected bit patterns
* @param {string} msg - message
*/
function assertBits( actual, bits, msg ) {
	let i;
	assert.equal( actual.length, bits.length, msg + ': length mismatch' );
	for ( i = 0; i < bits.length; i++ ) {
		assert.ok( Object.is( actual[ i ], fromHex( bits[ i ] ) ), msg + '[' + i + ']: expected ' + bits[ i ] + ', got ' + toHex( actual[ i ] ) );
	}
}


// TESTS //

test( 'zlaunhr_col_getrfnp2: 3x3', function t() {
	const tc = findCase( '3x3' );
	const a = fromInterleaved( [ 0.5, 0.3, 0.2, -0.1, -0.3, 0.2, -0.1, 0.4, 0.6, -0.2, 0.1, 0.3, 0.2, -0.3, -0.4, 0.1, 0.5, 0.2 ] );
	const d = new Complex128Array( 3 );
	const info = zlaunhr_col_getrfnp2( 3, 3, a, 1, 3, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 4x3 (M>N)', function t() {
	const tc = findCase( '4x3' );
	const a = fromInterleaved( [ 0.3, 0.2, 0.1, -0.4, -0.2, 0.3, 0.4, 0.1, -0.1, 0.5, 0.5, -0.2, 0.2, 0.3, -0.3, 0.1, 0.2, -0.2, -0.4, 0.2, 0.6, 0.1, 0.1, -0.3 ] );
	const d = new Complex128Array( 3 );
	const info = zlaunhr_col_getrfnp2( 4, 3, a, 1, 4, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 4x3 with a padding row left unchanged (LDA = 5)', function t() {
	const tc = findCase( '4x3_lda5' );
	const a = fromInterleaved( [ 0.3, 0.2, 0.1, -0.4, -0.2, 0.3, 0.4, 0.1, 5.0, -3.0, -0.1, 0.5, 0.5, -0.2, 0.2, 0.3, -0.3, 0.1, 5.0, -3.0, 0.2, -0.2, -0.4, 0.2, 0.6, 0.1, 0.1, -0.3, 5.0, -3.0 ] );
	const d = new Complex128Array( 3 );
	const info = zlaunhr_col_getrfnp2( 4, 3, a, 1, 5, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 3x4 (M<N)', function t() {
	const tc = findCase( '3x4' );
	const a = fromInterleaved( [ 0.4, 0.2, 0.1, -0.3, -0.2, 0.4, -0.1, 0.3, 0.5, -0.2, 0.2, 0.1, 0.2, -0.1, -0.3, 0.2, 0.6, 0.3, 0.1, 0.4, -0.2, -0.1, 0.3, 0.2 ] );
	const d = new Complex128Array( 3 );
	const info = zlaunhr_col_getrfnp2( 3, 4, a, 1, 3, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 1x1', function t() {
	const tc = findCase( '1x1' );
	const a = fromInterleaved( [ 0.7, 0.3 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 1, 1, a, 1, 1, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-14, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 1x1 negative', function t() {
	const tc = findCase( '1x1_neg' );
	const a = fromInterleaved( [ -0.5, 0.4 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 1, 1, a, 1, 1, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-14, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 5x1 column vector', function t() {
	const tc = findCase( '5x1' );
	const a = fromInterleaved( [ 0.6, 0.2, 0.3, -0.1, -0.2, 0.4, 0.1, 0.3, -0.4, -0.2 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 5, 1, a, 1, 5, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 1x5 row vector', function t() {
	const tc = findCase( '1x5' );
	const a = fromInterleaved( [ 0.6, 0.2, 0.3, -0.1, -0.2, 0.4, 0.1, 0.3, -0.4, -0.2 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 1, 5, a, 1, 1, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-14, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 5x5 (recursive)', function t() {
	const tc = findCase( '5x5' );
	const a = fromInterleaved( [ 0.50, 0.30, 0.20, -0.10, -0.30, 0.20, 0.10, 0.40, -0.20, -0.30, -0.10, 0.40, 0.60, -0.20, 0.10, 0.30, -0.20, -0.40, 0.30, 0.10, 0.20, -0.30, -0.40, 0.10, 0.50, 0.20, 0.30, -0.10, -0.10, 0.40, -0.30, 0.10, 0.20, 0.30, -0.10, -0.40, 0.60, 0.20, 0.40, -0.10, 0.40, -0.20, 0.10, 0.30, -0.20, 0.40, -0.30, -0.10, 0.50, 0.30 ] );
	const d = new Complex128Array( 5 );
	const info = zlaunhr_col_getrfnp2( 5, 5, a, 1, 5, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( reinterpret( a, 0 ), tc.a, 1e-13, 'a' );
	assertArrayClose( reinterpret( d, 0 ), tc.d, 1e-14, 'd' );
});

test( 'zlaunhr_col_getrfnp2: M=0 quick return', function t() {
	const a = fromInterleaved( [ 1.0, 2.0, 3.0, 4.0 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 0, 2, a, 1, 1, 0, d, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( reinterpret( a, 0 )[ 0 ], 1.0, 'a unchanged' );
});

test( 'zlaunhr_col_getrfnp2: N=0 quick return', function t() {
	const a = fromInterleaved( [ 1.0, 2.0, 3.0, 4.0 ] );
	const d = new Complex128Array( 1 );
	const info = zlaunhr_col_getrfnp2( 2, 0, a, 1, 2, 0, d, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( reinterpret( a, 0 )[ 0 ], 1.0, 'a unchanged' );
});

// DSIGN( ONE, DBLE( A(1,1) ) ) follows the sign bit of the real part, as gfortran evaluates it (ticket 0153):

test( 'zlaunhr_col_getrfnp2: row vector with Re(A(1,1)) = -0 takes DSIGN( ONE, -0 ) = -1, so D(1) = (1, +0) and A(1,1) = (-1, 0.5), as gfortran does (ticket 0153)', function t() {
	const tc = findCase( 'row_neg_zero_pivot' );
	const a = fromInterleaved( [ -0.0, 0.5, 0.4, -0.1, -0.3, 0.2 ] );
	const d = fromInterleaved( [ 9.0, 9.0 ] ); // poisoned: every part of D must be written
	zlaunhr_col_getrfnp2( 1, 3, a, 1, 1, 0, d, 1, 0 );
	assertBits( reinterpret( a, 0 ), tc.a_bits, 'a' );
	assertBits( reinterpret( d, 0 ), tc.d_bits, 'd' );
});

test( 'zlaunhr_col_getrfnp2: column vector with A(1,1) = (-0, -0) takes DSIGN( ONE, -0 ) = -1, so A(1,1) = (-1, -0) and the column is divided by it, as gfortran does (ticket 0153)', function t() {
	const tc = findCase( 'col_neg_zero_pivot' );
	const a = fromInterleaved( [ -0.0, -0.0, 0.4, -0.1, -0.3, 0.2 ] );
	const d = fromInterleaved( [ 9.0, 9.0 ] ); // poisoned: every part of D must be written
	zlaunhr_col_getrfnp2( 3, 1, a, 1, 3, 0, d, 1, 0 );
	assertBits( reinterpret( a, 0 ), tc.a_bits, 'a' );
	assertBits( reinterpret( d, 0 ), tc.d_bits, 'd' );
});

test( 'zlaunhr_col_getrfnp2: 1x1 with A(1,1) = (-0, 0.25) gives D(1) = (1, +0) and A(1,1) = (-1, 0.25), as gfortran does (ticket 0153)', function t() {
	const tc = findCase( 'one_by_one_neg_zero' );
	const a = fromInterleaved( [ -0.0, 0.25 ] );
	const d = fromInterleaved( [ 9.0, 9.0 ] ); // poisoned: every part of D must be written
	zlaunhr_col_getrfnp2( 1, 1, a, 1, 1, 0, d, 1, 0 );
	assertBits( reinterpret( a, 0 ), tc.a_bits, 'a' );
	assertBits( reinterpret( d, 0 ), tc.d_bits, 'd' );
});
