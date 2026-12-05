/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqge from './../lib/strided.js';

// FIXTURES //

import no_equil from './fixtures/no_equil.json' with { type: 'json' };
import row_equil from './fixtures/row_equil.json' with { type: 'json' };
import col_equil from './fixtures/col_equil.json' with { type: 'json' };
import both_equil from './fixtures/both_equil.json' with { type: 'json' };
import amax_large from './fixtures/amax_large.json' with { type: 'json' };
import amax_small from './fixtures/amax_small.json' with { type: 'json' };

// FUNCTIONS //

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
	let relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

// Common input matrix (3x3, column-major)
/**
* InputA.
*
* @private
* @returns {*} result
*/
function inputA( ) {
	return new Float64Array( [ 2.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 4.0 ] );
}

/**
* InputR.
*
* @private
* @returns {*} result
*/
function inputR( ) {
	return new Float64Array( [ 0.5, 1.0, 0.8 ] );
}

/**
* InputC.
*
* @private
* @returns {*} result
*/
function inputC( ) {
	return new Float64Array( [ 0.6, 1.0, 0.7 ] );
}

// TESTS //

test( 'dlaqge: no equilibration (rowcnd >= thresh, colcnd >= thresh, amax in range)', function t() { // eslint-disable-line max-len

	const tc = no_equil;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.5, 0.6, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: row equilibration only (rowcnd < thresh)', function t() {

	const tc = row_equil;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.01, 0.6, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: column equilibration only (colcnd < thresh)', function t() {

	const tc = col_equil;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.5, 0.01, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: both row and column equilibration', function t() {

	const tc = both_equil;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.01, 0.01, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: row scaling triggered by amax > large', function t() {

	const tc = amax_large;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.5, 0.6, 1.0e300, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: row scaling triggered by amax < small', function t() {

	const tc = amax_small;
	const A = inputA();
	const equed = [ '' ];
	const out = dlaqge( 3, 3, A, 1, 3, 0, inputR(), 1, 0, inputC(), 1, 0, 0.5, 0.6, 1.0e-320, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
});

test( 'dlaqge: quick return M=0', function t() {
	const equed = [ '' ];
	const A = new Float64Array( 0 );
	const out = dlaqge( 0, 3, A, 1, 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 3 ), 1, 0, 0.5, 0.6, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns A' );
	assert.equal( equed[ 0 ], 'none' );
});

test( 'dlaqge: quick return N=0', function t() {
	const equed = [ '' ];
	const A = new Float64Array( 0 );
	const out = dlaqge( 3, 0, A, 1, 1, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 0 ), 1, 0, 0.5, 0.6, 4.0, equed ); // eslint-disable-line max-len
	assert.strictEqual( out, A, 'returns A' );
	assert.equal( equed[ 0 ], 'none' );
});


// Reference: SMALL = DLAMCH( 'Safe minimum' ) / DLAMCH( 'Precision' ) = 2^-1022 / 2^-52 = 2^-970, LARGE = 1/SMALL = 2^970. Using DLAMCH( 'Epsilon' ) = 2^-53 instead gives SMALL = 2^-969 and LARGE = 2^969, so AMAX = 1.5*2^-970 and AMAX = 1.5*2^969 lie inside the reference range [2^-970, 2^970] but outside the epsilon-based one.
test( 'dlaqge: amax just above reference SMALL (2^-970) is left unscaled (ticket 0089)', function t() { // eslint-disable-line max-len
	const equed = [ '' ];
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dlaqge( 2, 2, A, 1, 2, 0, new Float64Array( [ 2.0, 4.0 ] ), 1, 0, new Float64Array( [ 2.0, 4.0 ] ), 1, 0, 1.0, 1.0, 1.5 * Math.pow( 2.0, -970 ), equed ); // eslint-disable-line max-len
	assert.equal( equed[ 0 ], 'none' );
	assert.deepEqual( Array.from( A ), [ 1.0, 2.0, 3.0, 4.0 ] );
});

test( 'dlaqge: amax just below reference LARGE (2^970) is left unscaled (ticket 0089)', function t() { // eslint-disable-line max-len
	const equed = [ '' ];
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dlaqge( 2, 2, A, 1, 2, 0, new Float64Array( [ 2.0, 4.0 ] ), 1, 0, new Float64Array( [ 2.0, 4.0 ] ), 1, 0, 1.0, 1.0, 1.5 * Math.pow( 2.0, 969 ), equed ); // eslint-disable-line max-len
	assert.equal( equed[ 0 ], 'none' );
	assert.deepEqual( Array.from( A ), [ 1.0, 2.0, 3.0, 4.0 ] );
});
