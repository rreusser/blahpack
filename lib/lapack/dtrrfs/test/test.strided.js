

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtrrfs from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_trans from './fixtures/lower_trans.json' with { type: 'json' };
import upper_unit_diag from './fixtures/upper_unit_diag.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import lower_unit_trans from './fixtures/lower_unit_trans.json' with { type: 'json' };
import upper_trans from './fixtures/upper_trans.json' with { type: 'json' };
import upper_unit_trans from './fixtures/upper_unit_trans.json' with { type: 'json' };
import lower_unit_no_trans from './fixtures/lower_unit_no_trans.json' with { type: 'json' };
import inexact_x from './fixtures/inexact_x.json' with { type: 'json' };

// FUNCTIONS //

/**
* Creates workspace arrays for dtrrfs.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @returns {Object} workspace object with WORK and IWORK
*/
function createWorkspace( N ) {
	return {
		WORK: new Float64Array( 3 * N ),
		IWORK: new Int32Array( N )
	};
}

/**
* Calls dtrrfs with column-major layout and returns FERR, BERR, info.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {string} trans - 'no-transpose', 'transpose', or 'conjugate-transpose'
* @param {string} diag - 'non-unit' or 'unit'
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Float64Array} A - triangular matrix, col-major, N x N
* @param {Float64Array} B - right-hand side, col-major, N x nrhs
* @param {Float64Array} X - solution, col-major, N x nrhs
* @returns {Object} { info, ferr, berr }
*/
function callDtrrfs( uplo, trans, diag, N, nrhs, A, B, X ) {
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const ws = createWorkspace( N );
	const info = dtrrfs(
		uplo, trans, diag, N, nrhs,
		A, 1, N, 0,       // A: col-major strides
		B, 1, N, 0,       // B: col-major strides
		X, 1, N, 0,       // X: col-major strides
		FERR, 1, 0,
		BERR, 1, 0,
		ws.WORK, 1, 0,
		ws.IWORK, 1, 0
	);
	return { info: info, ferr: FERR, berr: BERR };
}

// TESTS //

test( 'dtrrfs: upper_no_trans', function t() {
	const tc = upper_no_trans;
	// A = [2 1 3; 0 4 5; 0 0 6] col-major
	const A = new Float64Array([ 2, 0, 0, 1, 4, 0, 3, 5, 6 ]);
	const B = new Float64Array([ 13, 23, 18 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	// ferr should be small (exact solution)
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: lower_trans', function t() {
	const tc = lower_trans;
	// L = [2 0 0; 1 4 0; 3 5 6] col-major
	const A = new Float64Array([ 2, 1, 3, 0, 4, 5, 0, 0, 6 ]);
	const B = new Float64Array([ 13, 23, 18 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'lower', 'transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: upper_unit_diag', function t() {
	const tc = upper_unit_diag;
	// A = [1 2 3; 0 1 4; 0 0 1] col-major
	const A = new Float64Array([ 1, 0, 0, 2, 1, 0, 3, 4, 1 ]);
	const B = new Float64Array([ 14, 14, 3 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'upper', 'no-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: lower_no_trans', function t() {
	const tc = lower_no_trans;
	// L = [3 0 0; 2 5 0; 1 4 7] col-major
	const A = new Float64Array([ 3, 2, 1, 0, 5, 4, 0, 0, 7 ]);
	const B = new Float64Array([ 3, 12, 30 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'lower', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: multi_rhs', function t() {
	const tc = multi_rhs;
	const A = new Float64Array([ 2, 0, 0, 1, 4, 0, 3, 5, 6 ]);
	// B is 3x2 col-major: [13,23,18, 26,50,36]
	const B = new Float64Array([ 13, 23, 18, 26, 50, 36 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 2, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.equal( result.berr[ 1 ], tc.berr[ 1 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr[0] should be small, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 1 ] < 1e-13, 'ferr[1] should be small, got ' + result.ferr[ 1 ] );
});

test( 'dtrrfs: n_zero', function t() {
	const tc = n_zero;
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const info = dtrrfs(
		'upper', 'no-transpose', 'non-unit', 0, 1,
		A, 1, 1, 0,
		B, 1, 1, 0,
		X, 1, 1, 0,
		FERR, 1, 0,
		BERR, 1, 0,
		WORK, 1, 0,
		IWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'dtrrfs: nrhs_zero', function t() {
	const tc = nrhs_zero;
	const A = new Float64Array([ 2, 0, 0, 1, 4, 0, 3, 5, 6 ]);
	const B = new Float64Array( 9 );
	const X = new Float64Array( 9 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const info = dtrrfs(
		'upper', 'no-transpose', 'non-unit', 3, 0,
		A, 1, 3, 0,
		B, 1, 3, 0,
		X, 1, 3, 0,
		FERR, 1, 0,
		BERR, 1, 0,
		WORK, 1, 0,
		IWORK, 1, 0
	);
	assert.equal( info, tc.info );
});

test( 'dtrrfs: lower_unit_trans', function t() {
	const tc = lower_unit_trans;
	// L = [1 0 0; 2 1 0; 3 5 1] col-major
	const A = new Float64Array([ 1, 2, 3, 0, 1, 5, 0, 0, 1 ]);
	const B = new Float64Array([ 14, 17, 3 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'lower', 'transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: upper_trans', function t() {
	const tc = upper_trans;
	// A = [2 1 3; 0 4 5; 0 0 6] col-major (upper triangular)
	const A = new Float64Array([ 2, 0, 0, 1, 4, 0, 3, 5, 6 ]);
	const B = new Float64Array([ 2, 9, 31 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'upper', 'transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: upper_unit_trans', function t() {
	const tc = upper_unit_trans;
	// A = [1 2 3; 0 1 4; 0 0 1] col-major (upper, unit diagonal)
	const A = new Float64Array([ 1, 0, 0, 2, 1, 0, 3, 4, 1 ]);
	const B = new Float64Array([ 1, 4, 14 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'upper', 'transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: lower_unit_no_trans', function t() {
	const tc = lower_unit_no_trans;
	// L = [1 0 0; 2 1 0; 3 5 1] col-major
	const A = new Float64Array([ 1, 2, 3, 0, 1, 5, 0, 0, 1 ]);
	const B = new Float64Array([ 1, 4, 16 ]);
	const X = new Float64Array( tc.x );
	const result = callDtrrfs( 'lower', 'no-transpose', 'unit', 3, 1, A, B, X );
	assert.equal( result.info, tc.info );
	assert.equal( result.berr[ 0 ], tc.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});


test( 'dtrrfs: FERR bounds the true forward error of a perturbed solution', function t() {
	var trueErr;
	var result;
	var A;
	var B;
	var X;

	// A = [2 1 3; 0 4 5; 0 0 6], exact solution x = [1, 2, 3]:
	A = new Float64Array([ 2, 0, 0, 1, 4, 0, 3, 5, 6 ]);
	B = new Float64Array([ 13, 23, 18 ]);
	X = new Float64Array([ 1.001, 2, 3 ]);
	trueErr = 0.001 / 3.0; // max|X - x| / max|X|
	result = callDtrrfs( 'upper', 'no-transpose', 'non-unit', 3, 1, A, B, X );
	assert.equal( result.info, 0 );
	assert.ok( result.ferr[ 0 ] >= trueErr, 'ferr should bound the true error, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-2, 'ferr should not be absurdly large, got ' + result.ferr[ 0 ] );
});

test( 'dtrrfs: inexact_x (BERR of a perturbed X; a zero row of |A|*|X| + |B| takes the SAFE1 branch)', function t() {
	const tc = inexact_x;
	const A = new Float64Array([ 2, 0, 0, 0, 1, 4, 0, 0, 3, 5, 6, 0, 0, 0, 0, 7 ]);
	const B = new Float64Array([ 13, 23, 18, 7, 13, 23, 18, 0 ]);
	const X = new Float64Array([ 1.1, 1.9, 3.05, 0.9, 1.1, 1.9, 3.05, 0.0 ]);
	const result = callDtrrfs( 'upper', 'no-transpose', 'non-unit', 4, 2, A, B, X );
	assert.equal( result.info, tc.info );
	assert.deepStrictEqual( Array.from( result.berr ), tc.berr, 'berr' );
	assert.deepStrictEqual( Array.from( result.ferr ), tc.ferr, 'ferr' );
});
