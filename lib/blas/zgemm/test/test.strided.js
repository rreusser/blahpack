/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemm from './../lib/index.js';
import base from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import zgemm_basic_nn from './fixtures/zgemm_basic_nn.json' with { type: 'json' };
import zgemm_conja from './fixtures/zgemm_conja.json' with { type: 'json' };
import zgemm_alpha_beta from './fixtures/zgemm_alpha_beta.json' with { type: 'json' };
import zgemm_m_zero from './fixtures/zgemm_m_zero.json' with { type: 'json' };
import zgemm_transb from './fixtures/zgemm_transb.json' with { type: 'json' };
import zgemm_conjb from './fixtures/zgemm_conjb.json' with { type: 'json' };
import zgemm_transa_n from './fixtures/zgemm_transa_n.json' with { type: 'json' };
import zgemm_alpha_zero_beta_zero from './fixtures/zgemm_alpha_zero_beta_zero.json' with { type: 'json' };
import zgemm_alpha_zero_beta_scale from './fixtures/zgemm_alpha_zero_beta_scale.json' with { type: 'json' };
import zgemm_conja_conjb from './fixtures/zgemm_conja_conjb.json' with { type: 'json' };
import zgemm_transa_transb from './fixtures/zgemm_transa_transb.json' with { type: 'json' };
import zgemm_transa_conjb from './fixtures/zgemm_transa_conjb.json' with { type: 'json' };
import zgemm_conja_transb from './fixtures/zgemm_conja_transb.json' with { type: 'json' };
import zgemm_k_zero from './fixtures/zgemm_k_zero.json' with { type: 'json' };
import zgemm_nt_beta_scale from './fixtures/zgemm_nt_beta_scale.json' with { type: 'json' };
import zgemm_cc_beta_nonzero from './fixtures/zgemm_cc_beta_nonzero.json' with { type: 'json' };
import zgemm_nc_beta_scale from './fixtures/zgemm_nc_beta_scale.json' with { type: 'json' };
import zgemm_tn_beta_nonzero from './fixtures/zgemm_tn_beta_nonzero.json' with { type: 'json' };
import zgemm_cn_beta_nonzero from './fixtures/zgemm_cn_beta_nonzero.json' with { type: 'json' };
import zgemm_ct_beta_nonzero from './fixtures/zgemm_ct_beta_nonzero.json' with { type: 'json' };
import zgemm_tc_beta_nonzero from './fixtures/zgemm_tc_beta_nonzero.json' with { type: 'json' };
import zgemm_tt_beta_nonzero from './fixtures/zgemm_tt_beta_nonzero.json' with { type: 'json' };
import kZeroBetaOneNN from './fixtures/zgemm_k_zero_beta_one_nn.json' with { type: 'json' };
import kZeroBetaOneNC from './fixtures/zgemm_k_zero_beta_one_nc.json' with { type: 'json' };
import kZeroBetaOneTN from './fixtures/zgemm_k_zero_beta_one_tn.json' with { type: 'json' };
import kZeroBetaOneCT from './fixtures/zgemm_k_zero_beta_one_ct.json' with { type: 'json' };
import kZeroBetaOneCC from './fixtures/zgemm_k_zero_beta_one_cc.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= 1e-14, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

// FUNCTIONS //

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

test( 'zgemm: main export is a function', function t() {
	assert.strictEqual( typeof zgemm, 'function' );
});

test( 'zgemm: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof zgemm.strided, 'function' );
});

test( 'zgemm: basic N,N (M=2, N=2, K=2)', function t() {

	const tc = zgemm_basic_nn;
	const A = new Complex128Array( [ 1, 1, 2, 0, 3, 0, 4, 1 ] );
	const B = new Complex128Array( [ 1, 0, 0, -1, 0, 1, 1, 0 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_basic_nn c' );
});

test( 'zgemm: conjugate transpose A (C=A^H*B)', function t() {

	const tc = zgemm_conja;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 1, 1, 2, 0 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'conjugate-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA c' );
});

test( 'zgemm: alpha and beta scaling', function t() {

	const tc = zgemm_alpha_beta;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 3, 2 ] );
	const C = new Complex128Array( [ 1, 1, 0, 0, 0, 0, 1, 1 ] );
	const alpha = new Complex128( 2, 1 );
	const beta = new Complex128( 1, -1 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_beta c' );
});

test( 'zgemm: M=0 quick return', function t() {

	const tc = zgemm_m_zero;
	const A = new Complex128Array( 0 );
	const B = new Complex128Array( 0 );
	const C = new Complex128Array( [ 99, 88 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 1, 0 );
	const result = base( 'no-transpose', 'no-transpose', 0, 2, 2, alpha, A, 1, 1, 0, B, 1, 1, 0, beta, C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_m_zero c' );
});

test( 'zgemm: transpose B (C=A*B^T)', function t() {

	const tc = zgemm_transb;
	const A = new Complex128Array( [ 1, 1, 2, 0, 0, 1, 1, -1 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 1, 0 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transB c' );
});

test( 'zgemm: conjugate transpose B (C=A*B^H)', function t() {

	const tc = zgemm_conjb;
	const A = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 0, 2 ] );
	const B = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjB c' );
});

test( 'zgemm: transpose A, no transpose B (C=A^T*B)', function t() {

	const tc = zgemm_transa_n;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 1, 1, 2, 0 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_N c' );
});

test( 'zgemm: alpha=0, beta=0 (C should be zeroed)', function t() {

	const tc = zgemm_alpha_zero_beta_zero;
	const A = new Complex128Array( [ 1, 1, 2, 0, 0, 0, 0, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 0, 0, 0 ] );
	const C = new Complex128Array( [ 5, 3, 7, 2, 1, 1, 9, 4 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_zero_beta_zero c' ); // eslint-disable-line max-len
});

test( 'zgemm: alpha=0, non-trivial beta (C := beta*C)', function t() {

	const tc = zgemm_alpha_zero_beta_scale;
	const A = new Complex128Array( [ 1, 1, 0, 0, 0, 0, 0, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0 ] );
	const C = new Complex128Array( [ 2, 1, 3, 2, 4, 3, 5, 4 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 2, 1 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_zero_beta_scale c' ); // eslint-disable-line max-len
});

test( 'zgemm: alpha=0, beta=1 quick return (C unchanged)', function t() {

	const A = new Complex128Array( [ 1, 1, 0, 0, 0, 0, 0, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0 ] );
	const C = new Complex128Array( [ 2, 1, 3, 2, 4, 3, 5, 4 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 1, 0 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assert.deepStrictEqual( toArray( reinterpret( C, 0 ) ), [ 2, 1, 3, 2, 4, 3, 5, 4 ] ); // eslint-disable-line max-len
});

test( 'zgemm: conjugate A, conjugate B (C=A^H*B^H)', function t() {

	const tc = zgemm_conja_conjb;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const B = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'conjugate-transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA_conjB c' ); // eslint-disable-line max-len
});

test( 'zgemm: transpose A, transpose B (C=A^T*B^T)', function t() {

	const tc = zgemm_transa_transb;
	const A = new Complex128Array( [ 1, 1, 2, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 1, 1, -1 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_transB c' ); // eslint-disable-line max-len
});

test( 'zgemm: transpose A, conjugate B (C=A^T*B^H)', function t() {

	const tc = zgemm_transa_conjb;
	const A = new Complex128Array( [ 1, 1, 2, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_conjB c' ); // eslint-disable-line max-len
});

test( 'zgemm: conjugate A, transpose B (C=A^H*B^T)', function t() {

	const tc = zgemm_conja_transb;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 1, 1, -1 ] );
	const C = new Complex128Array( 4 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'conjugate-transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA_transB c' ); // eslint-disable-line max-len
});

test( 'zgemm: K=0 (C := beta*C)', function t() {

	const tc = zgemm_k_zero;
	const A = new Complex128Array( 0 );
	const B = new Complex128Array( 0 );
	const C = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 2, 0 );
	const result = base( 'no-transpose', 'no-transpose', 2, 2, 0, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_k_zero c' );
});

test( 'zgemm: N,T with non-trivial beta', function t() {

	const tc = zgemm_nt_beta_scale;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 2, 1 );
	const result = base( 'no-transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_NT_beta_scale c' ); // eslint-disable-line max-len
});

test( 'zgemm: C,C with non-zero beta', function t() {

	const tc = zgemm_cc_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0.5, 0.5 );
	const result = base( 'conjugate-transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CC_beta_nonzero c' ); // eslint-disable-line max-len
});

test( 'zgemm: N,C with non-trivial beta', function t() {

	const tc = zgemm_nc_beta_scale;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 2, 0 );
	const result = base( 'no-transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_NC_beta_scale c' ); // eslint-disable-line max-len
});

test( 'zgemm: T,N with non-zero beta', function t() {

	const tc = zgemm_tn_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 1, 1, 2, 0 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 1, 1 );
	const result = base( 'transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TN_beta_nonzero c' ); // eslint-disable-line max-len
});

test( 'zgemm: C,N with non-zero beta', function t() {

	const tc = zgemm_cn_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 1, 1, 2, 0 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 1, 1 );
	const result = base( 'conjugate-transpose', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CN_beta_nonzero c' ); // eslint-disable-line max-len
});

test( 'zgemm: C,T with non-zero beta', function t() {

	const tc = zgemm_ct_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 1, 1, -1 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0.5, 0 );
	const result = base( 'conjugate-transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CT_beta_nonzero c' ); // eslint-disable-line max-len
});

test( 'zgemm: T,C with non-zero beta', function t() {

	const tc = zgemm_tc_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0.5, 0 );
	const result = base( 'transpose', 'conjugate-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TC_beta_nonzero c' ); // eslint-disable-line max-len
});

test( 'zgemm: T,T with non-zero beta', function t() {

	const tc = zgemm_tt_beta_nonzero;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 1, 1, -1 ] );
	const C = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0.5, 0 );
	const result = base( 'transpose', 'transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TT_beta_nonzero c' ); // eslint-disable-line max-len
});

// strided validation tests

test( 'zgemm: strided throws TypeError for invalid transa', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	assert.throws( function throws() {
		zgemm.strided( 'invalid', 'no-transpose', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zgemm: strided throws TypeError for invalid transb', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	assert.throws( function throws() {
		zgemm.strided( 'no-transpose', 'invalid', 2, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zgemm: strided throws RangeError for negative M', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	assert.throws( function throws() {
		zgemm.strided( 'no-transpose', 'no-transpose', -1, 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemm: strided throws RangeError for negative N', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	assert.throws( function throws() {
		zgemm.strided( 'no-transpose', 'no-transpose', 2, -1, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemm: strided throws RangeError for negative K', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	assert.throws( function throws() {
		zgemm.strided( 'no-transpose', 'no-transpose', 2, 2, -1, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemm: K = 0 and beta = (1,0) leave C untouched, Inf, NaN and -0 included (ticket 0158)', function t() {
	const cases = [
		[ 'no-transpose', 'no-transpose', kZeroBetaOneNN ],
		[ 'no-transpose', 'conjugate-transpose', kZeroBetaOneNC ],
		[ 'transpose', 'no-transpose', kZeroBetaOneTN ],
		[ 'conjugate-transpose', 'transpose', kZeroBetaOneCT ],
		[ 'conjugate-transpose', 'conjugate-transpose', kZeroBetaOneCC ]
	];
	const alpha = new Complex128( 0.5, 0.25 );
	const beta = new Complex128( 1.0, 0.0 );
	let C;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		// Column-major 2x2 C: (Inf, 2), (-0, -0), (NaN, 3), (-Inf, -0):
		C = new Complex128Array( [ Infinity, 2.0, -0.0, -0.0, NaN, 3.0, -Infinity, -0.0 ] );
		base( cases[ i ][ 0 ], cases[ i ][ 1 ], 2, 2, 0, alpha, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
		assertReference( reinterpret( C, 0 ), cases[ i ][ 2 ].c, cases[ i ][ 2 ].name + ' column-major' ); // eslint-disable-line max-len

		// The same C stored row-major:
		C = new Complex128Array( [ Infinity, 2.0, NaN, 3.0, -0.0, -0.0, -Infinity, -0.0 ] );
		base( cases[ i ][ 0 ], cases[ i ][ 1 ], 2, 2, 0, alpha, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, beta, C, 2, 1, 0 ); // eslint-disable-line max-len
		C = reinterpret( C, 0 );
		assertReference( [ C[ 0 ], C[ 1 ], C[ 4 ], C[ 5 ], C[ 2 ], C[ 3 ], C[ 6 ], C[ 7 ] ], cases[ i ][ 2 ].c, cases[ i ][ 2 ].name + ' row-major' ); // eslint-disable-line max-len
	}
});
