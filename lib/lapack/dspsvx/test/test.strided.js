/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsptrf from '../../dsptrf/lib/base.js';
import dspsvx from './../lib/strided.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_f_upper from './fixtures/fact_f_upper.json' with { type: 'json' };
import fact_f_lower from './fixtures/fact_f_lower.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import n_one_lower from './fixtures/n_one_lower.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import ill_conditioned from './fixtures/ill_conditioned.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import multi_rhs_lower from './fixtures/multi_rhs_lower.json' with { type: 'json' };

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
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Helper: call dspsvx with packed storage arrays.
*
* @private
* @param {string} fact - 'not-factored' or 'factored'
* @param {string} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} nrhs - right-hand sides
* @param {Float64Array} AP - original packed matrix
* @param {Float64Array} AFP - factored packed matrix (input if factored)
* @param {Int32Array} IPIV - pivot indices (input if factored)
* @param {Float64Array} B - RHS matrix (col-major, N-by-nrhs)
* @returns {Object} result with info, x, rcond, ferr, berr, afp, ipiv
*/
function callDspsvx( fact, uplo, N, nrhs, AP, AFP, IPIV, B ) {
	const rcond = new Float64Array( 1 );
	const IWORK = new Int32Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( Math.max( 1, 3 * N ) );
	const X = new Float64Array( N * nrhs );

	const info = dspsvx( fact, uplo, N, nrhs, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': X,
		'rcond': rcond[ 0 ],
		'ferr': FERR,
		'berr': BERR,
		'afp': AFP,
		'ipiv': IPIV
	};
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

// FUNCTIONS (ERROR BOUNDS) //

const EPS = 2.220446049250313e-16; // double-precision machine epsilon

/**
* Asserts that an error-bound estimate agrees with the reference within a factor of 2.
*
* Error bounds and backward errors measure rounding error, so they inherit the
* summation-order differences of the JS kernels (ticket 0133) and are not
* bit-exact; a relative tolerance is too strict and max(|expected|, 1) checked
* nothing (ticket 0145). A factor of 2 still fails a wrong formula or scaling.
* A bound below eps is compared only as staying below eps.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {string} msg - assertion message
*/
function assertBoundClose( actual, expected, msg ) {
	// Below eps a bound measures a residual at rounding level, and its value is
	// noise: only its staying below eps carries meaning (ticket 0145).
	if ( Math.abs( expected ) < EPS ) {
		assert.ok( Math.abs( actual ) < EPS, msg + ': expected below eps (' + expected + '), got ' + actual );
		return;
	}
	assert.ok( actual / expected >= 0.5 && actual / expected <= 2.0, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that each entry of an array of error-bound estimates agrees with the reference within a factor of 2 (tickets 0133, 0145).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertBoundArrayClose( actual, expected, msg ) {
	var i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertBoundClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'dspsvx: fact_n_upper', function t() {

	const tc = fact_n_upper;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertArrayClose( toArray( res.afp ), tc.afp, 1e-14, 'afp' );
});

test( 'dspsvx: fact_n_lower', function t() {

	const tc = fact_n_lower;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertArrayClose( toArray( res.afp ), tc.afp, 1e-14, 'afp' );
});

test( 'dspsvx: fact_f_upper', function t() {

	const tc = fact_f_upper;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( AP );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	dsptrf( 'upper', 3, AFP, 1, 0, IPIV, 1, 0 );
	const res = callDspsvx( 'factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: fact_f_lower', function t() {

	const tc = fact_f_lower;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( AP );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	dsptrf( 'lower', 3, AFP, 1, 0, IPIV, 1, 0 );
	const res = callDspsvx( 'factored', 'lower', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: n_zero', function t() {

	const tc = n_zero;
	const AP = new Float64Array( 1 );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 1 );
	const res = callDspsvx( 'not-factored', 'upper', 0, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
});

test( 'dspsvx: n_one_upper', function t() {

	const tc = n_one_upper;
	const AP = new Float64Array( [ 4.0 ] );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( [ 8.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 1, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: n_one_lower', function t() {

	const tc = n_one_lower;
	const AP = new Float64Array( [ 5.0 ] );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( [ 15.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 1, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: singular', function t() {

	const tc = singular;
	const AP = new Float64Array( [ 1.0, 2.0, 4.0 ] );
	const AFP = new Float64Array( 3 );
	const IPIV = new Int32Array( 2 );
	const B = new Float64Array( [ 1.0, 2.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 2, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.rcond, tc.rcond, 'rcond' );
});

test( 'dspsvx: ill_conditioned', function t() {

	const tc = ill_conditioned;
	const AP = new Float64Array( [ 1.0, 0.5, 1.0/3.0, 1.0/3.0, 0.25, 0.2 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-10, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-10, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: multi_rhs', function t() {

	const tc = multi_rhs;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0, 18.0, 31.0, 35.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'dspsvx: multi_rhs_lower', function t() {

	const tc = multi_rhs_lower;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0, 18.0, 31.0, 35.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( toArray( res.x ), tc.x, 1e-14, 'x' );
	assertClose( res.rcond, tc.rcond, 1e-14, 'rcond' );
	assertBoundArrayClose( toArray( res.ferr ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( res.berr ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});
