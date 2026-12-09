
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ztrrfs from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_conj_trans from './fixtures/lower_conj_trans.json' with { type: 'json' };
import upper_unit_diag from './fixtures/upper_unit_diag.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import lower_unit_conj_trans from './fixtures/lower_unit_conj_trans.json' with { type: 'json' };
import upper_conj_trans from './fixtures/upper_conj_trans.json' with { type: 'json' };
import upper_unit_conj_trans from './fixtures/upper_unit_conj_trans.json' with { type: 'json' };
import lower_unit_no_trans from './fixtures/lower_unit_no_trans.json' with { type: 'json' };
import { reinterpret } from '../../../util.js';
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Creates workspace arrays for ztrrfs.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @returns {Object} workspace object with WORK and RWORK
*/
function createWorkspace( N ) {
	return {
		'WORK': new Complex128Array( 2 * N ),
		'RWORK': new Float64Array( N )
	};
}

/**
* Calls ztrrfs with column-major layout and returns FERR, BERR, info.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {string} trans - 'no-transpose' or 'conjugate-transpose'
* @param {string} diag - 'non-unit' or 'unit'
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Complex128Array} A - triangular matrix, col-major, N x N
* @param {Complex128Array} B - right-hand side, col-major, N x nrhs
* @param {Complex128Array} X - solution, col-major, N x nrhs
* @returns {Object} result object
*/
function callZtrrfs( uplo, trans, diag, N, nrhs, A, B, X ) {

	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const ws = createWorkspace( N );
	const info = ztrrfs( uplo, trans, diag, N, nrhs, A, 1, N, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, ws.WORK, 1, 0, ws.RWORK, 1, 0 ); // eslint-disable-line max-len
	const result = {
		'info': info,
		'ferr': FERR,
		'berr': BERR
	};
	return result;
}

// TESTS //

test( 'ztrrfs: upper_no_trans', function t() {

	const tc = upper_no_trans;
	const A = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 1, 2, 4, 1, 0, 0, 3, 1, 5, 2, 6, 1 ] );
	const B = new Complex128Array( [ 6, 4, 9, 3, 6, 1 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: lower_conj_trans', function t() {

	const tc = lower_conj_trans;
	const A = new Complex128Array( [ 2, 1, 1, 2, 3, 1, 0, 0, 4, 1, 5, 2, 0, 0, 0, 0, 6, 1 ] );
	const B = new Complex128Array( [ 7, -7, 11, -9, 5, -7 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'lower', 'conjugate-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: upper_unit_diag', function t() {

	const tc = upper_unit_diag;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 2, 1, 1, 0, 0, 0, 3, 2, 4, 1, 1, 0 ] );
	const B = new Complex128Array( [ 14, 8, 14, 3, 3, 0 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'upper', 'no-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: lower_no_trans', function t() {

	const tc = lower_no_trans;
	const A = new Complex128Array( [ 3, 1, 2, 1, 1, 1, 0, 0, 5, 2, 4, 1, 0, 0, 0, 0, 7, 1 ] );
	const B = new Complex128Array( [ 3, 1, 7, 3, 12, 3 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'lower', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: multi_rhs', function t() {

	const tc = multi_rhs;
	const A = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 1, 2, 4, 1, 0, 0, 3, 1, 5, 2, 6, 1 ] );
	const B = new Complex128Array( [ 6, 4, 9, 3, 6, 1, 7, 5, 15, -1, 7, -5 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 2, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.equal( result.berr[ 1 ], tc.berr[ 1 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr[0] should be small, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 1 ] < 1e-13, 'ferr[1] should be small, got ' + result.ferr[ 1 ] );
});

test( 'ztrrfs: n_zero', function t() {

	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );
	const info = ztrrfs( 'upper', 'no-transpose', 'non-unit', 0, 1, A, 1, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'ztrrfs: nrhs_zero', function t() {

	const tc = nrhs_zero;
	const A = new Complex128Array( 9 );
	const B = new Complex128Array( 9 );
	const X = new Complex128Array( 9 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrrfs( 'upper', 'no-transpose', 'non-unit', 3, 0, A, 1, 3, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'ztrrfs: lower_unit_conj_trans', function t() {

	const tc = lower_unit_conj_trans;
	const A = new Complex128Array( [ 1, 0, 2, 1, 3, 2, 0, 0, 1, 0, 5, 1, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 6, -3, 6, -1, 1, 0 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'lower', 'conjugate-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: upper_conj_trans', function t() {

	const tc = upper_conj_trans;
	const A = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 1, 2, 4, 1, 0, 0, 3, 1, 5, 2, 6, 1 ] );
	const B = new Complex128Array( [ 2, -1, 5, -3, 14, -4 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'upper', 'conjugate-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: upper_unit_conj_trans', function t() {

	const tc = upper_unit_conj_trans;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 2, 1, 1, 0, 0, 0, 3, 2, 4, 1, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 3, -1, 8, -3 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'upper', 'conjugate-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: lower_unit_no_trans', function t() {

	const tc = lower_unit_no_trans;
	const A = new Complex128Array( [ 1, 0, 2, 1, 3, 2, 0, 0, 1, 0, 5, 1, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 3, 1, 9, 3 ] );
	const X = new Complex128Array( tc.x );
	const result = callZtrrfs( 'lower', 'no-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: FERR bounds the true forward error of a perturbed solution', function t() {
	var trueErr;
	var result;
	var A;
	var B;
	var X;

	// A = [2+i 1 3; 0 4 5i; 0 0 6], exact solution x = [1, 2, 3], B = A*x:
	A = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 0, 0, 5, 6, 0 ] );
	B = new Complex128Array( [ 13, 1, 8, 15, 18, 0 ] );
	X = new Complex128Array( [ 1.001, 0, 2, 0, 3, 0 ] );
	trueErr = 0.001 / 3.0; // max|X - x| / max|X|
	result = callZtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, 0 );
	assert.ok( result.ferr[ 0 ] >= trueErr, 'ferr should bound the true error, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-2, 'ferr should not be absurdly large, got ' + result.ferr[ 0 ] );
});

test( 'ztrrfs: a decoupled row with X(i) = B(i) = 0 takes the SAFE1 branch of BERR (matches the reference)', function t() {
	const cases = [ safe1_upper, safe1_lower ];
	let FERR;
	let BERR;
	let info;
	let trans;
	let uplo;
	let tc;
	let xv;
	let X;
	let i;
	let k;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ];
		uplo = ( tc.name.indexOf( 'upper' ) >= 0 ) ? 'upper' : 'lower';
		trans = ( uplo === 'upper' ) ? 'no-transpose' : 'conjugate-transpose';
		X = new Complex128Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = ztrrfs( uplo, trans, 'non-unit', 5, 1, new Complex128Array( tc.a ), 1, 5, 0, new Complex128Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 10 ), 1, 0, new Float64Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = reinterpret( X, 0 );
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.strictEqual( xv[ k ], tc.x[ k ], tc.name + ' x[' + k + ']' );
		}
		assert.strictEqual( BERR[ 0 ], tc.berr[ 0 ], tc.name + ' berr' );
		assert.strictEqual( FERR[ 0 ], tc.ferr[ 0 ], tc.name + ' ferr' );
	}
});
