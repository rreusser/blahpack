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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zlaic1 from './../lib/strided.js';
import { assertReference, toHex } from '../../../../test/harness/exact.js';


// FIXTURES //

import signed_zero_hex_job1_sest0 from './fixtures/signed_zero_hex_job1_sest0.json' with { type: 'json' };
import signed_zero_hex_job1_tiny_s1_le_s2 from './fixtures/signed_zero_hex_job1_tiny_s1_le_s2.json' with { type: 'json' };
import signed_zero_hex_job1_tiny_s1_gt_s2 from './fixtures/signed_zero_hex_job1_tiny_s1_gt_s2.json' with { type: 'json' };
import signed_zero_hex_job1_normal_b_pos from './fixtures/signed_zero_hex_job1_normal_b_pos.json' with { type: 'json' };
import signed_zero_hex_job1_normal_b_neg from './fixtures/signed_zero_hex_job1_normal_b_neg.json' with { type: 'json' };
import signed_zero_hex_job2_sest0 from './fixtures/signed_zero_hex_job2_sest0.json' with { type: 'json' };
import signed_zero_hex_job2_tiny_s1_le_s2 from './fixtures/signed_zero_hex_job2_tiny_s1_le_s2.json' with { type: 'json' };
import signed_zero_hex_job2_tiny_s1_gt_s2 from './fixtures/signed_zero_hex_job2_tiny_s1_gt_s2.json' with { type: 'json' };
import signed_zero_hex_job2_normal_test_pos from './fixtures/signed_zero_hex_job2_normal_test_pos.json' with { type: 'json' };
import signed_zero_hex_job2_normal_b_pos from './fixtures/signed_zero_hex_job2_normal_b_pos.json' with { type: 'json' };
import signed_zero_hex_job2_normal_b_neg from './fixtures/signed_zero_hex_job2_normal_b_neg.json' with { type: 'json' };
import signed_zero_hex_job1_tiny_complex_alpha from './fixtures/signed_zero_hex_job1_tiny_complex_alpha.json' with { type: 'json' };
import signed_zero_hex_job2_tiny_complex_alpha from './fixtures/signed_zero_hex_job2_tiny_complex_alpha.json' with { type: 'json' };

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlaic1.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});



// FUNCTIONS //

/**
* Finds a test case by name.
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
* Asserts that two scalars are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - error message
*/
function assertClose( actual, expected, tol, msg ) {

	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are approximately equal.
*
* @private
* @param {Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - relative tolerance
* @param {string} msg - error message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;

	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a Float64Array to a regular array.
*
* @private
* @param {Float64Array} arr - input array
* @returns {Array} output array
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
* Runs a single zlaic1 test case.
*
* @private
* @param {string} caseName - fixture name
* @param {string} job - job string
* @param {number} j - vector length
* @param {Array} xVals - interleaved re/im for x
* @param {Array} wVals - interleaved re/im for w
* @param {number} sest - singular value estimate
* @param {number} gammaR - real part of gamma
* @param {number} gammaI - imaginary part of gamma
*/
function runCase( caseName, job, j, xVals, wVals, sest, gammaR, gammaI ) { // eslint-disable-line max-params

	const tc = findCase( caseName );
	const x = new Complex128Array( xVals );
	const w = new Complex128Array( wVals );
	const gamma = new Complex128( gammaR, gammaI );
	const sestpr = new Float64Array( 1 );
	const sv = new Complex128Array( 1 );
	const cv = new Complex128Array( 1 );

	zlaic1( job, j, x, 1, 0, sest, w, 1, 0, gamma, sestpr, sv, 0, cv, 0 );

	assertClose( sestpr[ 0 ], tc.sestpr, 1e-14, caseName + ' sestpr' );
	assertArrayClose( toArray( reinterpret( sv, 0 ) ), tc.s, 1e-14, caseName + ' s' );
	assertArrayClose( toArray( reinterpret( cv, 0 ) ), tc.c, 1e-14, caseName + ' c' );
}


// TESTS //

test( 'zlaic1: job1_n3_normal', function t() {
	runCase( 'job1_n3_normal', 'largest-singular-value', 3, [ 0.6, 0.1, 0.5, -0.2, 0.4, 0.3 ], [ 0.3, 0.4, 0.7, -0.1, 0.2, 0.5 ], 2.5, 1.0, 0.5 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_n3_normal', function t() {
	runCase( 'job2_n3_normal', 'smallest-singular-value', 3, [ 0.6, 0.1, 0.5, -0.2, 0.4, 0.3 ], [ 0.3, 0.4, 0.7, -0.1, 0.2, 0.5 ], 2.5, 1.0, 0.5 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_sest0', function t() {
	runCase( 'job1_sest0', 'largest-singular-value', 2, [ 0.7, 0.0, 0.0, 0.7 ], [ 1.0, 0.0, 0.0, 1.0 ], 0.0, 0.5, 0.3 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_sest0', function t() {
	runCase( 'job2_sest0', 'smallest-singular-value', 2, [ 0.7, 0.0, 0.0, 0.7 ], [ 1.0, 0.0, 0.0, 1.0 ], 0.0, 0.5, 0.3 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_n1', function t() {
	runCase( 'job1_n1', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 0.5, 0.5 ], 3.0, 2.0, -1.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_n1', function t() {
	runCase( 'job2_n1', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 0.5, 0.5 ], 3.0, 2.0, -1.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_sest0_zero', function t() {
	runCase( 'job1_sest0_zero', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 0.0, 0.0 ], 0.0, 0.0, 0.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_sest0_zero', function t() {
	runCase( 'job2_sest0_zero', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 0.0, 0.0 ], 0.0, 0.0, 0.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_small_gamma', function t() {
	runCase( 'job1_small_gamma', 'largest-singular-value', 2, [ 0.6, 0.1, 0.5, -0.2 ], [ 0.3, 0.4, 0.7, -0.1 ], 1.0e10, 1.0e-20, 0.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_small_gamma', function t() {
	runCase( 'job2_small_gamma', 'smallest-singular-value', 2, [ 0.6, 0.1, 0.5, -0.2 ], [ 0.3, 0.4, 0.7, -0.1 ], 1.0e10, 1.0e-20, 0.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_small_alpha', function t() {
	runCase( 'job1_small_alpha', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0e-20, 0.0 ], 1.0e10, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_small_alpha', function t() {
	runCase( 'job2_small_alpha', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0e-20, 0.0 ], 1.0e10, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_tiny_sest', function t() {
	runCase( 'job1_tiny_sest', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 3.0, 4.0 ], 1.0e-20, 2.0, 1.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_tiny_sest', function t() {
	runCase( 'job2_tiny_sest', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 3.0, 4.0 ], 1.0e-20, 2.0, 1.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_small_alpha_s1_gt_s2', function t() {
	runCase( 'job1_small_alpha_s1_gt_s2', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0e-20, 0.0 ], 1.0, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_tiny_sest_s1_gt_s2', function t() {
	runCase( 'job1_tiny_sest_s1_gt_s2', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0, 0.0 ], 1.0e-20, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_small_alpha_s1_gt_s2', function t() {
	runCase( 'job2_small_alpha_s1_gt_s2', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0e-20, 0.0 ], 1.0, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_tiny_sest_s1_gt_s2', function t() {
	runCase( 'job2_tiny_sest_s1_gt_s2', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0, 0.0 ], 1.0e-20, 5.0, 3.0 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_normal_test_neg', function t() {
	runCase( 'job2_normal_test_neg', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 0.3, 0.1 ], 1.0, 2.0, 1.5 ); // eslint-disable-line max-len
});

test( 'zlaic1: job1_normal_b_neg', function t() {
	runCase( 'job1_normal_b_neg', 'largest-singular-value', 1, [ 1.0, 0.0 ], [ 2.0, 1.0 ], 1.0, 2.0, 1.5 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_normal_test_pos', function t() {
	runCase( 'job2_normal_test_pos', 'smallest-singular-value', 2, [ 0.8, 0.1, 0.3, -0.1 ], [ 0.5, 0.2, 0.4, -0.3 ], 5.0, 1.0, 0.5 ); // eslint-disable-line max-len
});

test( 'zlaic1: job2_normal_test_neg_b_neg', function t() {
	runCase( 'job2_normal_test_neg_b_neg', 'smallest-singular-value', 1, [ 1.0, 0.0 ], [ 1.0, 0.0 ], 10.0, 6.0, 5.291502622 ); // eslint-disable-line max-len
});


// COMPLEX MODULUS (ticket 0146) //

/**
* Runs a zlaic1 case and compares every output with the reference (bit for bit in the reference-exact mode, ticket 0152).
*
* @private
* @param {string} caseName - fixture name
* @param {string} job - job string
* @param {Array} wVals - interleaved re/im for w (x is the single entry 1)
* @param {number} sest - singular value estimate
* @param {Array} gammaVals - re/im of gamma
*/
function runExactCase( caseName, job, wVals, sest, gammaVals ) {
	const tc = findCase( caseName );
	const sestpr = new Float64Array( 1 );
	const sv = new Complex128Array( 1 );
	const cv = new Complex128Array( 1 );
	zlaic1( job, 1, new Complex128Array( [ 1.0, 0.0 ] ), 1, 0, sest, new Complex128Array( wVals ), 1, 0, new Complex128( gammaVals[ 0 ], gammaVals[ 1 ] ), sestpr, sv, 0, cv, 0 );
	assertReference( [ sestpr[ 0 ] ], [ toHex( tc.sestpr ) ], caseName + ' sestpr' );
	assertReference( toArray( reinterpret( sv, 0 ) ), tc.s.map( toHex ), caseName + ' s' );
	assertReference( toArray( reinterpret( cv, 0 ) ), tc.c.map( toHex ), caseName + ' c' );
}

test( 'zlaic1: ABS( ALPHA ), ABS( GAMMA ) and MAX( ABS( SINE ), ABS( COSINE ) ) match the reference bit for bit (complex ABS is hypot)', function t() {
	runExactCase( 'modulus_job1_sest0', 'largest-singular-value', [ 0.1, 0.4 ], 0.0, [ 0.6, 0.7 ] );
	runExactCase( 'modulus_job1_normal', 'largest-singular-value', [ 0.6, 0.7 ], 2.5, [ 0.1, 0.4 ] );
	runExactCase( 'modulus_job2_normal', 'smallest-singular-value', [ 0.1, 0.4 ], 2.5, [ 0.6, 0.7 ] );
	runExactCase( 'modulus_job2_sest0', 'smallest-singular-value', [ 1.2, 0.9 ], 0.0, [ 0.1, 0.4 ] );
} );


// SIGNED ZEROS (ticket 0143) //

test( 'zlaic1: a complex divided by a real divides as gfortran does, by ( d, +0 ), so zero parts carry the reference sign (bit for bit in the reference-exact mode, ticket 0152)', function t() {
	runExactCase( 'signed_zero_job1_sest0', 'largest-singular-value', [ 0.5, 0.0 ], 0.0, [ -0.0, 1.0 ] );
	runExactCase( 'signed_zero_job2_sest0', 'smallest-singular-value', [ 0.5, 0.0 ], 0.0, [ 0.0, 1.0 ] );
	runExactCase( 'signed_zero_job1_tiny_sest', 'largest-singular-value', [ 0.5, 0.0 ], 1.0e-20, [ -0.0, 3.0 ] );
	runExactCase( 'signed_zero_job2_tiny_sest', 'smallest-singular-value', [ 0.5, 0.0 ], 1.0e-20, [ 0.0, 3.0 ] );
	runExactCase( 'signed_zero_job1_normal', 'largest-singular-value', [ 0.5, 0.0 ], 2.5, [ -0.0, 0.4 ] );
	runExactCase( 'signed_zero_job2_normal', 'smallest-singular-value', [ 0.5, 0.0 ], 2.5, [ -0.0, 0.7 ] );
} );


test( 'zlaic1: matches the reference on signed zeros at every complex / real division, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const cases = [
		[ 'largest-singular-value', [ 0.5, 0.0 ], 0.0, [ -0.0, 1.0 ], signed_zero_hex_job1_sest0 ],
		[ 'largest-singular-value', [ 3.0, 0.0 ], 1.0e-20, [ -1.0, -0.0 ], signed_zero_hex_job1_tiny_s1_le_s2 ],
		[ 'largest-singular-value', [ 0.5, 0.0 ], 1.0e-20, [ -0.0, 3.0 ], signed_zero_hex_job1_tiny_s1_gt_s2 ],
		[ 'largest-singular-value', [ 0.5, 0.0 ], 2.5, [ -0.0, 0.4 ], signed_zero_hex_job1_normal_b_pos ],
		[ 'largest-singular-value', [ 1.0, 0.0 ], 1.0, [ -0.0, 0.5 ], signed_zero_hex_job1_normal_b_neg ],
		[ 'smallest-singular-value', [ 0.5, 0.0 ], 0.0, [ 0.0, 1.0 ], signed_zero_hex_job2_sest0 ],
		[ 'smallest-singular-value', [ 3.0, 0.0 ], 1.0e-20, [ -0.0, -0.5 ], signed_zero_hex_job2_tiny_s1_le_s2 ],
		[ 'smallest-singular-value', [ 0.5, 0.0 ], 1.0e-20, [ -0.0, -3.0 ], signed_zero_hex_job2_tiny_s1_gt_s2 ],
		[ 'smallest-singular-value', [ 0.5, 0.0 ], 2.5, [ -0.0, 0.7 ], signed_zero_hex_job2_normal_test_pos ],
		[ 'smallest-singular-value', [ 0.5, 0.0 ], 1.0, [ -0.0, 2.0 ], signed_zero_hex_job2_normal_b_pos ],
		[ 'smallest-singular-value', [ 0.1, 0.0 ], 1.0, [ -0.0, 0.8 ], signed_zero_hex_job2_normal_b_neg ],
		[ 'largest-singular-value', [ 0.5, 0.2 ], 1.0e-20, [ -0.0, 3.0 ], signed_zero_hex_job1_tiny_complex_alpha ],
		[ 'smallest-singular-value', [ 0.5, 0.2 ], 1.0e-20, [ -0.0, -3.0 ], signed_zero_hex_job2_tiny_complex_alpha ]
	];
	cases.forEach( function check( row ) {
		const tc = row[ 4 ];
		const sestpr = new Float64Array( 1 );
		const sv = new Complex128Array( 1 );
		const cv = new Complex128Array( 1 );
		zlaic1( row[ 0 ], 1, new Complex128Array( [ 1.0, 0.0 ] ), 1, 0, row[ 2 ], new Complex128Array( row[ 1 ] ), 1, 0, new Complex128( row[ 3 ][ 0 ], row[ 3 ][ 1 ] ), sestpr, sv, 0, cv, 0 );
		assertReference( [ sestpr[ 0 ] ].concat( toArray( reinterpret( sv, 0 ) ), toArray( reinterpret( cv, 0 ) ) ), tc.sestpr.concat( tc.s, tc.c ), tc.name );
	});
});
