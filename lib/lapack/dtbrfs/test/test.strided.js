/* eslint-disable no-restricted-syntax, max-len, function-paren-newline, function-call-argument-newline, require-jsdoc, max-statements-per-line */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtbrfs from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import upper_trans from './fixtures/upper_trans.json' with { type: 'json' };
import upper_unit_no_trans from './fixtures/upper_unit_no_trans.json' with { type: 'json' };
import lower_unit_trans from './fixtures/lower_unit_trans.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import lower_no_trans_kd1 from './fixtures/lower_no_trans_kd1.json' with { type: 'json' };
import lower_trans from './fixtures/lower_trans.json' with { type: 'json' };
import lower_unit_no_trans from './fixtures/lower_unit_no_trans.json' with { type: 'json' };
import upper_unit_trans from './fixtures/upper_unit_trans.json' with { type: 'json' };
import perturbed_upper_n_n from './fixtures/perturbed_upper_n_n.json' with { type: 'json' };
import perturbed_upper_n_u from './fixtures/perturbed_upper_n_u.json' with { type: 'json' };
import perturbed_upper_t_n from './fixtures/perturbed_upper_t_n.json' with { type: 'json' };
import perturbed_upper_t_u from './fixtures/perturbed_upper_t_u.json' with { type: 'json' };
import perturbed_lower_n_n from './fixtures/perturbed_lower_n_n.json' with { type: 'json' };
import perturbed_lower_n_u from './fixtures/perturbed_lower_n_u.json' with { type: 'json' };
import perturbed_lower_t_n from './fixtures/perturbed_lower_t_n.json' with { type: 'json' };
import perturbed_lower_t_u from './fixtures/perturbed_lower_t_u.json' with { type: 'json' };
import safe1_upper_n_n from './fixtures/safe1_upper_n_n.json' with { type: 'json' };

// FUNCTIONS //

/**
* Calls dtbrfs with column-major band layout and returns FERR, BERR, info.
*
* @private
* @param {string} uplo - triangle
* @param {string} trans - transpose
* @param {string} diag - diagonal type
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} kd - bandwidth
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Float64Array} AB - band matrix
* @param {Float64Array} B - right-hand side
* @param {Float64Array} X - solution
* @returns {Object} result with info, ferr, berr
*/
function callDtbrfs( uplo, trans, diag, N, kd, nrhs, AB, B, X ) {
	const IWORK = new Int32Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const ldab = kd + 1;

	const info = dtbrfs( uplo, trans, diag, N, kd, nrhs, AB, 1, ldab, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	return {
		'info': info,
		'ferr': FERR,
		'berr': BERR
	};
}

// TESTS //

test( 'dtbrfs: upper_no_trans (kd=2, N=4)', function t() {

	const tc = upper_no_trans;

	// A = [2 1 3 0; 0 4 5 2; 0 0 6 1; 0 0 0 3], kd=2, ldab=3, col-major
	const AB = new Float64Array( [ 0, 0, 2, 0, 1, 4, 3, 5, 6, 2, 1, 3 ] );
	const B = new Float64Array( [ 13, 31, 22, 12 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'no-transpose', 'non-unit', 4, 2, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: lower_no_trans (kd=2, N=4)', function t() {

	const tc = lower_no_trans;

	// A = [3 0 0 0; 2 5 0 0; 1 4 7 0; 0 6 2 8], kd=2, ldab=3, col-major
	const AB = new Float64Array( [ 3, 2, 1, 5, 4, 6, 7, 2, 0, 8, 0, 0 ] );
	const B = new Float64Array( [ 3, 12, 30, 50 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'lower', 'no-transpose', 'non-unit', 4, 2, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: upper_trans (kd=1, N=4)', function t() {

	const tc = upper_trans;

	// A = [2 1 0 0; 0 4 5 0; 0 0 6 1; 0 0 0 3], kd=1, ldab=2, col-major
	const AB = new Float64Array( [ 0, 2, 1, 4, 5, 6, 1, 3 ] );
	const B = new Float64Array( [ 2, 9, 28, 15 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'transpose', 'non-unit', 4, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: upper_unit_no_trans (kd=1, N=3)', function t() {

	const tc = upper_unit_no_trans;
	const AB = new Float64Array( [ 0, 0, 2, 0, 4, 0 ] );
	const B = new Float64Array( [ 5, 14, 3 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'no-transpose', 'unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12 );
});

test( 'dtbrfs: lower_unit_trans (kd=1, N=3)', function t() {

	const tc = lower_unit_trans;
	const AB = new Float64Array( [ 0, 2, 0, 5, 0, 0 ] );
	const B = new Float64Array( [ 5, 17, 3 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'lower', 'transpose', 'unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12 );
});

test( 'dtbrfs: multi_rhs (kd=2, N=4, nrhs=2)', function t() {

	const tc = multi_rhs;
	const AB = new Float64Array( [ 0, 0, 2, 0, 1, 4, 3, 5, 6, 2, 1, 3 ] );
	const B = new Float64Array( [ 13, 31, 22, 12, 31, 64, 43, 21 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'no-transpose', 'non-unit', 4, 2, 2, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.equal( result.berr[ 1 ], tc.berr[ 1 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
	assert.ok( result.ferr[ 1 ] < 1e-13 );
});

test( 'dtbrfs: n_zero', function t() {

	const tc = n_zero;
	const IWORK = new Int32Array( 1 );
	const BERR = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const AB = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const info = dtbrfs( 'upper', 'no-transpose', 'non-unit', 0, 1, 1, AB, 1, 2, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'dtbrfs: n_one (kd=0)', function t() {

	const tc = n_one;
	const AB = new Float64Array( [ 5.0 ] );
	const B = new Float64Array( [ 15.0 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'no-transpose', 'non-unit', 1, 0, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: lower_no_trans_kd1 (kd=1, N=3)', function t() {

	const tc = lower_no_trans_kd1;
	const AB = new Float64Array( [ 3, 2, 5, 4, 7, 0 ] );
	const B = new Float64Array( [ 3, 12, 29 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'lower', 'no-transpose', 'non-unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: lower_trans (kd=1, N=3)', function t() {

	const tc = lower_trans;
	const AB = new Float64Array( [ 3, 2, 5, 4, 7, 0 ] );
	const B = new Float64Array( [ 7, 22, 21 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'lower', 'transpose', 'non-unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13 );
});

test( 'dtbrfs: lower_unit_no_trans (kd=1, N=3)', function t() {

	const tc = lower_unit_no_trans;
	const AB = new Float64Array( [ 0, 2, 0, 5, 0, 0 ] );
	const B = new Float64Array( [ 1, 4, 13 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'lower', 'no-transpose', 'unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12 );
});

test( 'dtbrfs: upper_unit_trans (kd=1, N=3)', function t() {

	const tc = upper_unit_trans;
	const AB = new Float64Array( [ 0, 0, 2, 0, 4, 0 ] );
	const B = new Float64Array( [ 1, 4, 11 ] );
	const X = new Float64Array( tc.x );
	const result = callDtbrfs( 'upper', 'transpose', 'unit', 3, 1, 1, AB, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12 );
});

test( 'dtbrfs: FERR bounds the true forward error of a perturbed solution', function t() {
	var trueErr;
	var result;
	var AB;
	var B;
	var X;

	// A = [2 1 3; 0 4 5; 0 0 6], kd=2, exact solution x = [1, 2, 3]:
	AB = new Float64Array( [ 0, 0, 2, 0, 1, 4, 3, 5, 6 ] );
	B = new Float64Array( [ 13, 23, 18 ] );
	X = new Float64Array( [ 1.001, 2, 3 ] );
	trueErr = 0.001 / 3.0; // max|X - x| / max|X|
	result = callDtbrfs( 'upper', 'no-transpose', 'non-unit', 3, 2, 1, AB, B, X );
	assert.equal( result.info, 0 );
	assert.ok( result.ferr[ 0 ] >= trueErr, 'ferr should bound the true error, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-2, 'ferr should not be absurdly large, got ' + result.ferr[ 0 ] );
});

test( 'dtbrfs: perturbed X, N=5, kd=2, junk in every unused band slot (BERR and FERR match the reference)', function t() {
	const opts = {
		'upper': 'upper',
		'lower': 'lower',
		'n': 'no-transpose',
		't': 'transpose',
		'u': 'unit'
	};
	const cases = [ perturbed_upper_n_n, perturbed_upper_n_u, perturbed_upper_t_n, perturbed_upper_t_u, perturbed_lower_n_n, perturbed_lower_n_u, perturbed_lower_t_n, perturbed_lower_t_u, safe1_upper_n_n ];
	let parts;
	let res;
	let tc;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ];
		parts = tc.name.split( '_' );
		res = callDtbrfs( opts[ parts[ 1 ] ], opts[ parts[ 2 ] ], ( parts[ 3 ] === 'u' ) ? 'unit' : 'non-unit', 5, 2, 1, new Float64Array( tc.ab ), new Float64Array( tc.b ), new Float64Array( tc.x ) );
		assert.equal( res.info, tc.info, tc.name );
		assert.ok( Math.abs( res.berr[ 0 ] - tc.berr[ 0 ] ) <= 1e-13 * tc.berr[ 0 ], tc.name + ' berr ' + res.berr[ 0 ] + ' vs ' + tc.berr[ 0 ] );
		assert.ok( Math.abs( res.ferr[ 0 ] - tc.ferr[ 0 ] ) <= 1e-13 * tc.ferr[ 0 ], tc.name + ' ferr ' + res.ferr[ 0 ] + ' vs ' + tc.ferr[ 0 ] );
	}
});
