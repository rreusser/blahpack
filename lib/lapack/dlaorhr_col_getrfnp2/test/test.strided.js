/* eslint-disable no-restricted-syntax, camelcase */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlaorhr_col_getrfnp2 from './../lib/strided.js';
const stridedFn = dlaorhr_col_getrfnp2;


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixturePath = path.join( fixtureDir, 'dlaorhr_col_getrfnp2.jsonl' );
const lines = readFileSync( fixturePath, 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
* Asserts that two arrays are element-wise approximately equal.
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
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Runs a fixture-driven test case.
*
* @private
* @param {string} name - fixture case name
* @param {number} M - rows
* @param {number} N - columns
* @param {Array} input - column-major input data
* @param {number} dlen - length of D
*/
function runCase( name, M, N, input, dlen ) {
	const tc = findCase( name );
	const a = new Float64Array( input );
	const d = new Float64Array( dlen );
	const info = dlaorhr_col_getrfnp2( M, N, a, 1, Math.max( 1, M ), 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( a, tc.a, 1e-13, 'a' );
	assertArrayClose( d, tc.d, 1e-14, 'd' );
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

test( 'dlaorhr_col_getrfnp2: 3x3', function t() {
	runCase( '3x3', 3, 3, [ 0.5, 0.3, -0.2, -0.4, 0.6, 0.1, 0.2, -0.1, 0.7 ], 3 );
});

test( 'dlaorhr_col_getrfnp2: 4x3 (M>N)', function t() {
	runCase( '4x3', 4, 3, [ 0.7, -0.3, 0.2, -0.1, 0.1, 0.5, -0.4, 0.3, -0.2, 0.4, 0.6, -0.5 ], 3 );
});

test( 'dlaorhr_col_getrfnp2: 3x4 (M<N)', function t() {
	runCase( '3x4', 3, 4, [ 0.8, 0.1, -0.2, -0.3, 0.7, 0.2, 0.4, -0.5, 0.6, 0.1, 0.3, -0.4 ], 4 );
});

test( 'dlaorhr_col_getrfnp2: 1x1 positive', function t() {
	runCase( '1x1', 1, 1, [ 0.6 ], 1 );
});

test( 'dlaorhr_col_getrfnp2: 1x1 negative', function t() {
	runCase( '1x1_neg', 1, 1, [ -0.4 ], 1 );
});

test( 'dlaorhr_col_getrfnp2: column vector', function t() {
	runCase( 'col_vec', 4, 1, [ 0.7, -0.3, 0.5, -0.2 ], 1 );
});

test( 'dlaorhr_col_getrfnp2: row vector', function t() {
	runCase( 'row_vec', 1, 3, [ 0.4, -0.6, 0.3 ], 1 );
});

test( 'dlaorhr_col_getrfnp2: 5x5 (recursive)', function t() {
	runCase( '5x5', 5, 5, [ 0.7, -0.2, 0.1, -0.3, 0.4, -0.1, 0.6, 0.2, -0.4, 0.3, 0.3, -0.2, 0.8, 0.1, -0.5, -0.4, 0.5, -0.1, 0.7, 0.2, 0.2, -0.3, 0.4, -0.6, 0.9 ], 5 );
});

test( 'dlaorhr_col_getrfnp2: M=0 quick return', function t() {
	const a = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const d = new Float64Array( 1 );
	const info = dlaorhr_col_getrfnp2( 0, 3, a, 1, 1, 0, d, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( a[ 0 ], 1.0, 'a unchanged' );
});

test( 'dlaorhr_col_getrfnp2: N=0 quick return', function t() {
	const a = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const d = new Float64Array( 1 );
	const info = dlaorhr_col_getrfnp2( 3, 0, a, 1, 3, 0, d, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( a[ 0 ], 1.0, 'a unchanged' );
});

test( 'dlaorhr_col_getrfnp2: strided wrapper validation', function t() {
	let a, d;
	a = new Float64Array( [ 0.6 ] );
	d = new Float64Array( 1 );
	assert.throws( function fn1() {
		stridedFn( -1, 1, a, 1, 1, 0, d, 1, 0 );
	}, RangeError );
	assert.throws( function fn2() {
		stridedFn( 1, -1, a, 1, 1, 0, d, 1, 0 );
	}, RangeError );
	assert.equal( stridedFn( 0, 1, a, 1, 1, 0, d, 1, 0 ), 0 );
	assert.equal( stridedFn( 1, 0, a, 1, 1, 0, d, 1, 0 ), 0 );
});

test( 'dlaorhr_col_getrfnp2: row-major (3x3)', function t() {
	let i, j;
	const tc = findCase( '3x3' );

	// Same matrix as 3x3 test, but stored row-major
	const aRowMajor = new Float64Array( [ 0.5, -0.4, 0.2, 0.3, 0.6, -0.1, -0.2, 0.1, 0.7 ] ); // eslint-disable-line max-len
	const d = new Float64Array( 3 );

	// Row-major: strideA1 = 3 (row stride), strideA2 = 1 (col stride)
	const info = dlaorhr_col_getrfnp2( 3, 3, aRowMajor, 3, 1, 0, d, 1, 0 );
	assert.equal( info, tc.info, 'info' );

	// Transpose result for fixture comparison
	const aColMajor = new Float64Array( 9 );
	for ( i = 0; i < 3; i++ ) {
		for ( j = 0; j < 3; j++ ) {
			aColMajor[ i + ( j * 3 ) ] = aRowMajor[ ( i * 3 ) + j ];
		}
	}
	assertArrayClose( aColMajor, tc.a, 1e-13, 'a' );
	assertArrayClose( d, tc.d, 1e-14, 'd' );
});

test( 'dlaorhr_col_getrfnp2: column vector with negative pivot (closed form, L*U = A - D*e1)', function t() {
	// Single column [-2, 1, 4, -3]: D(1) = -sign(-2) = +1, U(1,1) = -2 - 1 = -3, L(i) = A(i) / U(1,1)
	const a = new Float64Array( [ -2.0, 1.0, 4.0, -3.0 ] );
	const d = new Float64Array( 1 );
	const orig = [ -2.0, 1.0, 4.0, -3.0 ];
	let i;
	const info = dlaorhr_col_getrfnp2( 4, 1, a, 1, 4, 0, d, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( d[ 0 ], 1.0, 'd' );
	assert.equal( a[ 0 ], -3.0, 'u11' );
	assertArrayClose( a, [ -3.0, -1.0 / 3.0, -4.0 / 3.0, 1.0 ], 1e-15, 'a' );

	// Reconstruction: L(i) * U(1,1) = A(i) for i > 1
	for ( i = 1; i < 4; i++ ) {
		assert.ok( Math.abs( ( a[ i ] * a[ 0 ] ) - orig[ i ] ) < 1e-14, 'reconstruct ' + i );
	}
});

// DSIGN( ONE, A(1,1) ) follows the sign bit of A(1,1), as gfortran evaluates it (ticket 0153):

test( 'dlaorhr_col_getrfnp2: row vector with A(1,1) = -0 takes DSIGN( ONE, -0 ) = -1, so D(1) = +1 and A(1,1) = -1, as gfortran does (ticket 0153)', function t() {
	const tc = findCase( 'row_neg_zero_pivot' );
	const a = new Float64Array( [ -0.0, 0.4, -0.3 ] );
	const d = new Float64Array( 1 );
	dlaorhr_col_getrfnp2( 1, 3, a, 1, 1, 0, d, 1, 0 );
	assertBits( a, tc.a_bits, 'a' );
	assertBits( d, tc.d_bits, 'd' );
});

test( 'dlaorhr_col_getrfnp2: column vector with A(1,1) = -0 takes DSIGN( ONE, -0 ) = -1, so D(1) = +1 and A(1,1) = -1, as gfortran does (ticket 0153)', function t() {
	const tc = findCase( 'col_neg_zero_pivot' );
	const a = new Float64Array( [ -0.0, 0.4, -0.3 ] );
	const d = new Float64Array( 1 );
	dlaorhr_col_getrfnp2( 3, 1, a, 1, 3, 0, d, 1, 0 );
	assertBits( a, tc.a_bits, 'a' );
	assertBits( d, tc.d_bits, 'd' );
});
