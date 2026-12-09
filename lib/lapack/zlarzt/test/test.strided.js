/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarzt from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlarzt.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Looks up a fixture test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {Float64Array} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	let i;

	const out = [];
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Asserts that two values are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - error message
*/
function assertClose( actual, expected, tol, msg ) {

	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const err = Math.abs( actual - expected ) / denom;
	assert.ok( err <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are approximately equal element-wise.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - tolerance
* @param {string} msg - error message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;

	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'zlarzt: K=1, backward/rowwise', function t() {

	const tc = findCase( 'k1_backward_rowwise' );
	const K = 1;
	const N = 5;

	// Column-major packing: strideV1=1 (rows), strideV2=K (columns)
	const V = new Complex128Array( new Float64Array( tc.V ) );
	const TAU = new Complex128Array( new Float64Array( tc.TAU ) );
	const T = new Complex128Array( K * K );

	zlarzt( 'backward', 'rowwise', N, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );

	const Tv = reinterpret( T, 0 );
	assertArrayClose( toArray( Tv ), tc.T, 1e-14, 'T' );
});

test( 'zlarzt: K=3, backward/rowwise', function t() {

	const tc = findCase( 'k3_backward_rowwise' );
	const K = 3;
	const N = 8;

	// Column-major packing: strideV1=1 (rows), strideV2=K (columns)
	const V = new Complex128Array( new Float64Array( tc.V ) );
	const TAU = new Complex128Array( new Float64Array( tc.TAU ) );
	const T = new Complex128Array( K * K );

	zlarzt( 'backward', 'rowwise', N, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );

	const Tv = reinterpret( T, 0 );
	assertArrayClose( toArray( Tv ), tc.T, 1e-14, 'T' );
});

test( 'zlarzt: K=3, backward/rowwise, zero tau', function t() {

	const tc = findCase( 'k3_zero_tau' );
	const K = 3;
	const N = 8;

	// Same V entries as test 2
	const tc2 = findCase( 'k3_backward_rowwise' );
	const V = new Complex128Array( new Float64Array( tc2.V ) );
	const TAU = new Complex128Array( new Float64Array( tc.TAU ) );
	const T = new Complex128Array( K * K );

	// Column-major packing: strideV1=1 (rows), strideV2=K (columns)
	zlarzt( 'backward', 'rowwise', N, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );

	const Tv = reinterpret( T, 0 );
	assertArrayClose( toArray( Tv ), tc.T, 1e-14, 'T' );
});

test( 'zlarzt: N=0 still sets T (no quick return in the reference)', function t() {
	let i;

	const tc = findCase( 'n0_k3' );
	const K = 3;
	const T = new Complex128Array( K * K );
	const V = new Complex128Array( K );
	const TAU = new Complex128Array( new Float64Array( tc.TAU ) );
	const Tv = reinterpret( T, 0 );

	// Sentinel-filled T, as in the Fortran test:
	for ( i = 0; i < Tv.length; i += 1 ) {
		Tv[ i ] = -7.0;
	}
	zlarzt( 'backward', 'rowwise', 0, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );
	assertArrayClose( toArray( Tv ), tc.T, 1e-14, 'T' );
});

test( 'zlarzt: all-zero tau', function t() {
	let i;

	const K = 2;
	const N = 4;

	const V = new Complex128Array( K * N );
	const TAU = new Complex128Array( K ); // all zero
	const T = new Complex128Array( K * K );

	// Fill V with some values
	const Vv = reinterpret( V, 0 );
	Vv[ 0 ] = 1.0;
	Vv[ 1 ] = 0.5;
	Vv[ 2 ] = -0.3;
	Vv[ 3 ] = 0.2;

	// Column-major: strideV1=1 (rows), strideV2=K (columns)
	zlarzt( 'backward', 'rowwise', N, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );

	// With all-zero TAU, T should be all zeros
	const Tv = reinterpret( T, 0 );
	for ( i = 0; i < (2 * K * K); i += 1 ) {
		assert.equal( Tv[ i ], 0.0, 'T[' + i + '] should be zero' );
	}
});

test( 'zlarzt: non-unit strides for V', function t() {
	let i;

	const tc = findCase( 'k1_backward_rowwise' );
	const K = 1;
	const N = 5;

	// With K=1, add padding so strideV2=2 instead of 1:
	const V = new Complex128Array( 2 * N );
	const Vref = new Complex128Array( new Float64Array( tc.V ) );
	const Vv = reinterpret( V, 0 );
	const Vrefv = reinterpret( Vref, 0 );

	// Copy column-major with stride 2 between columns
	for ( i = 0; i < N; i += 1 ) {
		Vv[ (i * 4) ] = Vrefv[ (i * 2) ]; // eslint-disable-line no-mixed-operators
		Vv[ (i * 4) + 1 ] = Vrefv[ (i * 2) + 1 ]; // eslint-disable-line no-mixed-operators
	}

	const TAU = new Complex128Array( new Float64Array( tc.TAU ) );
	const T = new Complex128Array( K * K );

	// strideV1=1 (row stride), strideV2=2 (column stride with padding)
	zlarzt( 'backward', 'rowwise', N, K, V, 1, 2, 0, TAU, 1, 0, T, 1, K, 0 );

	const Tv = reinterpret( T, 0 );
	assertArrayClose( toArray( Tv ), tc.T, 1e-14, 'T with non-unit strides' );
});
