/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsytrf from './../../dsytrf/lib/base.js';
import dsysvx from './../lib/strided.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_f_upper from './fixtures/fact_f_upper.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import ill_conditioned from './fixtures/ill_conditioned.json' with { type: 'json' };
import n_zero_outputs from './fixtures/n_zero_outputs.json' with { type: 'json' };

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
* Helper to call dsysvx with standard col-major layout.
*/
function callDsysvx( fact, uplo, N, nrhs, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ) { // eslint-disable-line max-len
	return dsysvx( fact, uplo, N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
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

test( 'dsysvx: fact_n_upper', function t() {

	const tc = fact_n_upper;
	const A = new Float64Array( [ 4, 0, 0, 2, 5, 0, 1, 3, 6 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1, 2, 3 ] );
	const X = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 3 );
	const info = callDsysvx( 'not-factored', 'upper', 3, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( X ), tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-6, 'rcond' );
});

test( 'dsysvx: fact_n_lower', function t() {

	const tc = fact_n_lower;
	const A = new Float64Array( [ 4, 2, 1, 0, 5, 3, 0, 0, 6 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1, 2, 3 ] );
	const X = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 3 );
	const info = callDsysvx( 'not-factored', 'lower', 3, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( X ), tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-6, 'rcond' );
});

test( 'dsysvx: fact_f_upper (pre-factored)', function t() {

	const tc = fact_f_upper;
	const A = new Float64Array( [ 4, 0, 0, 2, 5, 0, 1, 3, 6 ] );
	const AF = new Float64Array( [ 4, 0, 0, 2, 5, 0, 1, 3, 6 ] );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1, 2, 3 ] );
	const X = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 3 );
	dsytrf( 'upper', 3, AF, 1, 3, 0, IPIV, 1, 0, new Float64Array( Math.max( 1, 3 * 32 ) ), 1, 0 );
	const info = callDsysvx( 'factored', 'upper', 3, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( X ), tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-6, 'rcond' );
});

test( 'dsysvx: n_zero', function t() {

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const AF = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 10 );
	const IWORK = new Int32Array( 1 );
	const info = callDsysvx( 'not-factored', 'upper', 0, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'dsysvx: singular', function t() {

	const tc = singular;
	const A = new Float64Array( [ 1, 0, 0, 0 ] );
	const AF = new Float64Array( 4 );
	const IPIV = new Int32Array( 2 );
	const B = new Float64Array( [ 1, 1 ] );
	const X = new Float64Array( 2 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 2 );
	const info = callDsysvx( 'not-factored', 'upper', 2, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( rcond[ 0 ], tc.rcond );
});

test( 'dsysvx: multi_rhs', function t() {

	const tc = multi_rhs;
	const A = new Float64Array( [ 4, 0, 0, 2, 5, 0, 1, 3, 6 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const X = new Float64Array( 6 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 3 );
	const info = callDsysvx( 'not-factored', 'upper', 3, 2, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( X ), tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-6, 'rcond' );
});

test( 'dsysvx: ill_conditioned', function t() {

	const tc = ill_conditioned;
	const A = new Float64Array( [ 1, 0, 0, 0.5, 1.0 / 3.0, 0, 1.0 / 3.0, 0.25, 0.2 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1, 1, 1 ] );
	const X = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 3 );
	const info = callDsysvx( 'not-factored', 'upper', 3, 1, A, AF, IPIV, B, X, rcond, FERR, BERR, WORK, IWORK ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( X ), tc.x, 1e-6, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-2, 'rcond' );
});

test( 'dsysvx: n_zero_outputs (N = 0 still sets rcond = 1 and FERR = BERR = 0, as the reference does)', function t() {
	const tc = n_zero_outputs;
	const A = new Float64Array( 1 );
	const AF = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 2 );
	const X = new Float64Array( 2 );
	const WORK = new Float64Array( 10 );
	const IWORK = new Int32Array( 4 );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0, -7.0 ] );
	const BERR = new Float64Array( [ -7.0, -7.0 ] );

	const info = dsysvx( 'not-factored', 'upper', 0, 2, A, 1, 1, 0, AF, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});
