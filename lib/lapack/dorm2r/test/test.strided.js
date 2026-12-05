/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dorm2r from './../lib/strided.js';

// FIXTURES //

import left_notrans from './fixtures/left_notrans.json' with { type: 'json' };
import left_trans from './fixtures/left_trans.json' with { type: 'json' };
import right_notrans from './fixtures/right_notrans.json' with { type: 'json' };
import right_trans from './fixtures/right_trans.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import k_zero from './fixtures/k_zero.json' with { type: 'json' };
import left_notrans_rect from './fixtures/left_notrans_rect.json' with { type: 'json' };
import left_trans_rect from './fixtures/left_trans_rect.json' with { type: 'json' };
import right_notrans_rect from './fixtures/right_notrans_rect.json' with { type: 'json' };
import right_trans_rect from './fixtures/right_trans_rect.json' with { type: 'json' };
import k_one from './fixtures/k_one.json' with { type: 'json' };
import qr_factor from './fixtures/qr_factor.json' with { type: 'json' };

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
* Returns the QR-factored A (4x4 column-major, from dgeqr2 of 4x3 input)
* and the TAU vector, as the Fortran test printed them (case qr_factor).
* These are used as inputs to dorm2r.
*
* Original A (4x3):
*   [1 5  9 ]
*   [2 6  10]
*   [3 7  11]
*   [4 8  12]
*
* After dgeqr2(4, 3, A, 4, TAU, WORK, info), A is overwritten with
* the R factor and Householder vectors.
*/
function getQRFactors() {
	return {
		'A': new Float64Array( qr_factor.A ),
		'TAU': new Float64Array( qr_factor.TAU )
	};
}

// TESTS //

test( 'dorm2r: left_notrans (Q*I = Q)', function t() {

	const tc = left_notrans;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'no-transpose', 4, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: left_trans (Q^T*I = Q^T)', function t() {

	const tc = left_trans;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'transpose', 4, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: right_notrans (I*Q = Q)', function t() {

	const tc = right_notrans;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'right', 'no-transpose', 4, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: right_trans (I*Q^T = Q^T)', function t() {

	const tc = right_trans;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'right', 'transpose', 4, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: m_zero (quick return)', function t() {

	const tc = m_zero;
	const qr = getQRFactors();
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dorm2r( 'left', 'no-transpose', 0, 4, 0, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 1, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
});

test( 'dorm2r: n_zero (quick return)', function t() {

	const tc = n_zero;
	const qr = getQRFactors();
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dorm2r( 'left', 'no-transpose', 4, 0, 0, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
});

test( 'dorm2r: k_zero (quick return)', function t() {

	const tc = k_zero;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'no-transpose', 4, 4, 0, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	const expected = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	assertArrayClose( C, expected, 1e-14, 'c' );
});

test( 'dorm2r: left_notrans_rect (Q * non-identity 4x2)', function t() {

	const tc = left_notrans_rect;
	const qr = getQRFactors();
	const C = new Float64Array([
		1.0,
		3.0,
		-1.0,
		2.0,
		2.0,
		0.0,
		4.0,
		-1.0
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'no-transpose', 4, 2, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: left_trans_rect (Q^T * non-identity 4x2)', function t() {

	const tc = left_trans_rect;
	const qr = getQRFactors();
	const C = new Float64Array([
		1.0,
		3.0,
		-1.0,
		2.0,
		2.0,
		0.0,
		4.0,
		-1.0
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'transpose', 4, 2, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: right_notrans_rect (2x4 * Q)', function t() {

	const tc = right_notrans_rect;
	const qr = getQRFactors();
	const C = new Float64Array([
		1.0,
		0.0,
		2.0,
		1.0,
		-1.0,
		3.0,
		4.0,
		-2.0
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'right', 'no-transpose', 2, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 2, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: right_trans_rect (2x4 * Q^T)', function t() {

	const tc = right_trans_rect;
	const qr = getQRFactors();
	const C = new Float64Array([
		1.0,
		0.0,
		2.0,
		1.0,
		-1.0,
		3.0,
		4.0,
		-2.0
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'right', 'transpose', 2, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 2, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: k_one (single reflector, left, notrans)', function t() {

	const tc = k_one;
	const qr = getQRFactors();
	const C = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	const WORK = new Float64Array( 100 );
	const info = dorm2r( 'left', 'no-transpose', 4, 4, 1, qr.A, 1, 4, 0, qr.TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0);
	assert.equal( info, tc.info );
	assertArrayClose( C, tc.c, 1e-14, 'c' );
});

test( 'dorm2r: Q * Q^T = I (orthogonality check)', function t() {

	const qr = getQRFactors();
	const WORK = new Float64Array( 100 );
	const Q = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	dorm2r( 'left', 'no-transpose', 4, 4, 3, qr.A, 1, 4, 0, qr.TAU, 1, 0, Q, 1, 4, 0, WORK, 1, 0);
	const qr2 = getQRFactors();
	dorm2r( 'left', 'transpose', 4, 4, 3, qr2.A, 1, 4, 0, qr2.TAU, 1, 0, Q, 1, 4, 0, WORK, 1, 0);
	const I4 = new Float64Array([
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		1
	]);
	assertArrayClose( Q, I4, 1e-14, 'Q*Q^T=I' );
});
