/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlaLinBerr from './../lib/strided.js';
import safe1_order from './fixtures/safe1_order.json' with { type: 'json' };


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zla_lin_berr.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
* Asserts two scalars are close within relative tolerance.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts element-wise closeness of two arrays.
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {number} tol - relative tolerance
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
* Builds a `Complex128Array` from an interleaved real/imaginary array.
*
* @private
* @param {Array} reim - interleaved real/imaginary values
* @returns {Complex128Array} complex array
*/
function toComplex( reim ) {
	return new Complex128Array( new Float64Array( reim ) );
}


// TESTS //

test( 'zlaLinBerr: basic_complex (n=4, nrhs=2)', function t() {

	const tc = findCase( 'basic_complex' );
	const res = toComplex([
		1.0e-10,
		2.0e-10,
		-3.0e-10,
		4.0e-10,
		5.0e-10,
		-6.0e-10,
		7.0e-10,
		8.0e-10,
		9.0e-10,
		-1.0e-10,
		-2.0e-10,
		3.0e-10,
		4.0e-10,
		5.0e-10,
		6.0e-10,
		-7.0e-10
	]);
	const ayb = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		10.0,
		20.0,
		30.0,
		40.0
	]);
	const berr = new Float64Array( 2 );
	zlaLinBerr( 4, 4, 2, res, 1, 4, 0, ayb, 1, 4, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: real_only residual (n=3, nrhs=2)', function t() {

	const tc = findCase( 'real_only' );
	const res = toComplex([
		1.0e-8,
		0.0,
		2.0e-8,
		0.0,
		3.0e-8,
		0.0,
		4.0e-8,
		0.0,
		5.0e-8,
		0.0,
		6.0e-8,
		0.0
	]);
	const ayb = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const berr = new Float64Array( 2 );
	zlaLinBerr( 3, 3, 2, res, 1, 3, 0, ayb, 1, 3, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: n_one (n=1, nrhs=1)', function t() {

	const tc = findCase( 'n_one' );
	const res = toComplex([ 1.0e-6, -2.0e-6 ]);
	const ayb = new Float64Array([ 2.0 ]);
	const berr = new Float64Array( 1 );
	zlaLinBerr( 1, 1, 1, res, 1, 1, 0, ayb, 1, 1, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: zero_ayb (skipped rows in max)', function t() {

	const tc = findCase( 'zero_ayb' );
	const res = toComplex([
		1.0e-8,
		2.0e-8,
		3.0e-8,
		4.0e-8,
		5.0e-8,
		6.0e-8,
		7.0e-8,
		8.0e-8,
		9.0e-8,
		1.0e-8,
		2.0e-8,
		3.0e-8
	]);
	const ayb = new Float64Array([
		0.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.0
	]);
	const berr = new Float64Array( 2 );
	zlaLinBerr( 3, 3, 2, res, 1, 3, 0, ayb, 1, 3, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: nrhs_zero (quick return, berr untouched)', function t() {

	const tc = findCase( 'nrhs_zero' );
	const res = toComplex([ 0.0, 0.0 ]);
	const ayb = new Float64Array([ 0.0 ]);
	const berr = new Float64Array([ 99.0 ]);
	zlaLinBerr( 3, 3, 0, res, 1, 3, 0, ayb, 1, 3, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: n_zero (no quick return in the reference: berr is zeroed)', function t() {

	const tc = findCase( 'n_zero' );
	const res = toComplex([ 0.0, 0.0 ]);
	const ayb = new Float64Array([ 0.0 ]);
	const berr = new Float64Array([ -7.0, -7.0 ]);
	zlaLinBerr( 0, 0, 2, res, 1, 0, 0, ayb, 1, 0, 0, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 0.0, 'berr' );
});

test( 'zlaLinBerr: non-unit stride and offset on berr', function t() {

	const tc = findCase( 'n_one' );
	const res = toComplex([ 1.0e-6, -2.0e-6 ]);
	const ayb = new Float64Array([ 2.0 ]);
	const berr = new Float64Array([ 0.0, 0.0, 0.0, 0.0 ]);
	zlaLinBerr( 1, 1, 1, res, 1, 1, 0, ayb, 1, 1, 0, berr, 2, 1 );
	assertClose( berr[ 1 ], tc.berr[ 0 ], 1e-12, 'berr[1]' );
	assert.equal( berr[ 0 ], 0.0 );
	assert.equal( berr[ 2 ], 0.0 );
	assert.equal( berr[ 3 ], 0.0 );
});

test( 'zlaLinBerr: non-unit stride on res and ayb', function t() {

	// Place the valid complex element at complex index 2 (Float64 offset 4); rest are unused:
	const tc = findCase( 'n_one' );
	const res = toComplex([
		0.0,
		0.0,
		0.0,
		0.0,
		1.0e-6,
		-2.0e-6,
		0.0,
		0.0
	]);
	const ayb = new Float64Array([
		0.0,
		0.0,
		2.0,
		0.0
	]);
	const berr = new Float64Array( 1 );
	zlaLinBerr( 1, 1, 1, res, 1, 1, 2, ayb, 1, 1, 2, berr, 1, 0 );
	assertArrayClose( berr, tc.berr, 1e-12, 'berr' );
});

test( 'zlaLinBerr: negative imag in CABS1 (|re|+|im|, not hypot)', function t() {

	// Verify CABS1 semantics explicitly: |3-4i| CABS1 = 7, not 5:
	const res = toComplex([ 3.0, -4.0 ]);
	const ayb = new Float64Array([ 1.0 ]);
	const berr = new Float64Array( 1 );
	zlaLinBerr( 1, 0, 1, res, 1, 1, 0, ayb, 1, 1, 0, berr, 1, 0 );
	assertClose( berr[ 0 ], 7.0, 1e-12, 'cabs1' );
});

test( 'zlaLinBerr: safe1_order (SAFE1 + CABS1(RES) adds SAFE1 to |re|+|im|, matches the reference bits)', function t() {
	const res = toComplex([ Math.pow( 2.0, -968 ), -3.0 * Math.pow( 2.0, -1022 ) ]);
	const ayb = new Float64Array([ 1.0 ]);
	const berr = new Float64Array( 1 );
	zlaLinBerr( 1, 1, 1, res, 1, 1, 0, ayb, 1, 1, 0, berr, 1, 0 );
	assertReference( berr, safe1_order.berr, 'berr' );
});
