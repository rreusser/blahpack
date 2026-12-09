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
import n_zero_outputs from './fixtures/n_zero_outputs.json' with { type: 'json' };

// FUNCTIONS //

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


// TESTS //

test( 'dspsvx: fact_n_upper', function t() {

	const tc = fact_n_upper;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
	assert.deepStrictEqual( toArray( res.afp ), tc.afp, 'afp' );
});

test( 'dspsvx: fact_n_lower', function t() {

	const tc = fact_n_lower;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
	assert.deepStrictEqual( toArray( res.afp ), tc.afp, 'afp' );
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
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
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
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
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
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'dspsvx: n_one_lower', function t() {

	const tc = n_one_lower;
	const AP = new Float64Array( [ 5.0 ] );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( [ 15.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 1, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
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
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'dspsvx: multi_rhs', function t() {

	const tc = multi_rhs;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0, 18.0, 31.0, 35.0 ] );
	const res = callDspsvx( 'not-factored', 'upper', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'dspsvx: multi_rhs_lower', function t() {

	const tc = multi_rhs_lower;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( [ 7.0, 10.0, 10.0, 18.0, 31.0, 35.0 ] );
	const res = callDspsvx( 'not-factored', 'lower', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( res.x ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'dspsvx: n_zero_outputs (N = 0 still sets rcond = 1 and FERR = BERR = 0, as the reference does)', function t() {
	const tc = n_zero_outputs;
	const AP = new Float64Array( 1 );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 2 );
	const X = new Float64Array( 2 );
	const WORK = new Float64Array( 4 );
	const IWORK = new Int32Array( 4 );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0, -7.0 ] );
	const BERR = new Float64Array( [ -7.0, -7.0 ] );

	const info = dspsvx( 'not-factored', 'upper', 0, 2, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});
