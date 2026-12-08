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
import { assertReference, fromHex } from '../../../../test/harness/exact.js';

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
import reforder_nn_7x5x6 from './fixtures/reforder_nn_7x5x6.json' with { type: 'json' };
import reforder_nn_6x6x9_beta0 from './fixtures/reforder_nn_6x6x9_beta0.json' with { type: 'json' };
import reforder_nn_5x7x4_beta1 from './fixtures/reforder_nn_5x7x4_beta1.json' with { type: 'json' };
import reforder_nt_7x5x6 from './fixtures/reforder_nt_7x5x6.json' with { type: 'json' };
import reforder_nc_5x7x9 from './fixtures/reforder_nc_5x7x9.json' with { type: 'json' };
import reforder_nn_3x3x2050 from './fixtures/reforder_nn_3x3x2050.json' with { type: 'json' };
import reforder_nc_5x4x1100_beta1 from './fixtures/reforder_nc_5x4x1100_beta1.json' with { type: 'json' };
import reforder_nt_4x5x1030_beta0 from './fixtures/reforder_nt_4x5x1030_beta0.json' with { type: 'json' };
import reforder_tn_7x5x6 from './fixtures/reforder_tn_7x5x6.json' with { type: 'json' };
import reforder_tt_5x7x9 from './fixtures/reforder_tt_5x7x9.json' with { type: 'json' };
import reforder_tc_6x5x8_beta0 from './fixtures/reforder_tc_6x5x8_beta0.json' with { type: 'json' };
import reforder_cn_7x6x5 from './fixtures/reforder_cn_7x6x5.json' with { type: 'json' };
import reforder_ct_5x5x7 from './fixtures/reforder_ct_5x5x7.json' with { type: 'json' };
import reforder_cc_7x7x9 from './fixtures/reforder_cc_7x7x9.json' with { type: 'json' };
import reforder_nn_17x13x33 from './fixtures/reforder_nn_17x13x33.json' with { type: 'json' };
import reforder_cn_13x17x33 from './fixtures/reforder_cn_13x17x33.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays hold the same numbers (-0 and NaN included): the fixtures print 17 significant digits, which round-trip to the reference's doubles.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayExact( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_basic_nn c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_beta c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_m_zero c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transB c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjB c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_N c' );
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_zero_beta_zero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_alpha_zero_beta_scale c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA_conjB c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_transB c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_transA_conjB c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_conjA_transB c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_k_zero c' );
});

test( 'zgemm: alpha=0 and K=0 scale only the M x N block of a padded C', function t() { // eslint-disable-line max-len
	const cases = [
		[ zgemm_alpha_zero_beta_zero, [ 5, 3, 7, 2, 1, 1, 9, 4 ], 0, 0, 0, 0, 2 ],
		[ zgemm_alpha_zero_beta_scale, [ 2, 1, 3, 2, 4, 3, 5, 4 ], 0, 0, 2, 1, 2 ],
		[ zgemm_k_zero, [ 1, 2, 3, 4, 5, 6, 7, 8 ], 1, 0, 2, 0, 0 ]
	];
	let Cv, tc, i, j, k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];

		// 2x2 C inside 3x3 column-major storage (ldc = 3), padding = 7:
		const C = new Complex128Array( 9 );
		Cv = reinterpret( C, 0 );
		Cv.fill( 7.0 );
		for ( j = 0; j < 2; j++ ) {
			for ( i = 0; i < 2; i++ ) {
				Cv[ 2 * ( i + ( 3 * j ) ) ] = tc[ 1 ][ 2 * ( i + ( 2 * j ) ) ];
				Cv[ ( 2 * ( i + ( 3 * j ) ) ) + 1 ] = tc[ 1 ][ ( 2 * ( i + ( 2 * j ) ) ) + 1 ];
			}
		}
		base( 'no-transpose', 'no-transpose', 2, 2, tc[ 6 ], new Complex128( tc[ 2 ], tc[ 3 ] ), new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 9 ), 1, 3, 0, new Complex128( tc[ 4 ], tc[ 5 ] ), C, 1, 3, 0 ); // eslint-disable-line max-len
		assertArrayExact( [ Cv[ 0 ], Cv[ 1 ], Cv[ 2 ], Cv[ 3 ], Cv[ 6 ], Cv[ 7 ], Cv[ 8 ], Cv[ 9 ] ], tc[ 0 ].c, tc[ 0 ].name + ' padded' ); // eslint-disable-line max-len
		assertArrayExact( [ Cv[ 4 ], Cv[ 5 ], Cv[ 10 ], Cv[ 11 ], Cv[ 12 ], Cv[ 13 ], Cv[ 14 ], Cv[ 15 ], Cv[ 16 ], Cv[ 17 ] ], [ 7, 7, 7, 7, 7, 7, 7, 7, 7, 7 ], tc[ 0 ].name + ' padding untouched' ); // eslint-disable-line max-len
	}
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_NT_beta_scale c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CC_beta_nonzero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_NC_beta_scale c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TN_beta_nonzero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CN_beta_nonzero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_CT_beta_nonzero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TC_beta_nonzero c' ); // eslint-disable-line max-len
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
	assertArrayExact( toArray( reinterpret( C, 0 ) ), tc.c, 'zgemm_TT_beta_nonzero c' ); // eslint-disable-line max-len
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


// Reference order (ticket 0133): every layout of the same logical matrices gives gfortran's bits.

var TRANS = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30).
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @returns {Float64Array} filled array
*/
function fill( n, st ) {
	const out = new Float64Array( n );
	let s, u, k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out[ k ] = ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 );
			break;
		case 1:
			out[ k ] = 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) );
			break;
		case 2:
			out[ k ] = -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) );
			break;
		default:
			out[ k ] = u - 0.5;
		}
	}
	return out;
}

/**
* Copies a column-major matrix (interleaved doubles, leading dimension `ld`) into new NaN-poisoned storage of a given layout.
*
* @private
* @param {Float64Array} src - column-major source
* @param {PositiveInteger} ld - leading dimension of `src` (complex elements)
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Object} `{ buf, s1, s2, off }` (strides and offset in complex elements)
*/
function store( src, ld, rows, cols, layout ) {
	let off, s1, s2, i, j, p, q;
	if ( layout === 'col' ) {
		s1 = 1;
		s2 = rows;
		off = 0;
	} else if ( layout === 'row' ) {
		s1 = cols;
		s2 = 1;
		off = 0;
	} else if ( layout === 'reversed' ) {
		s1 = -cols;
		s2 = 1;
		off = ( rows - 1 ) * cols;
	} else {
		s1 = 2;
		s2 = ( 2 * rows ) + 3;
		off = 1;
	}
	const buf = new Float64Array( 2 * ( off + 1 + ( Math.abs( s1 ) * rows ) + ( Math.abs( s2 ) * cols ) ) ).fill( NaN ); // eslint-disable-line max-len
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			p = 2 * ( off + ( i * s1 ) + ( j * s2 ) );
			q = 2 * ( i + ( j * ld ) );
			buf[ p ] = src[ q ];
			buf[ p + 1 ] = src[ q + 1 ];
		}
	}
	return {
		'buf': buf,
		's1': s1,
		's2': s2,
		'off': off
	};
}

/**
* Runs a reference-order fixture with A, B and C stored in a given layout (unused slots NaN, which must stay NaN in C).
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'reversed'` or `'general'`
* @returns {Array<number>} the M x N result, column-major, interleaved
*/
function runReference( tc, layout ) {
	let p, i, j;
	const st = {
		'seed': tc.seed
	};
	const ra = ( tc.transa === 'N' ) ? tc.M : tc.K;
	const ca = ( tc.transa === 'N' ) ? tc.K : tc.M;
	const rb = ( tc.transb === 'N' ) ? tc.K : tc.N;
	const cb = ( tc.transb === 'N' ) ? tc.N : tc.K;
	const A = fill( 2 * tc.lda * ca, st );
	const B = fill( 2 * tc.ldb * cb, st );
	const C0 = fill( 2 * tc.ldc * tc.N, st );
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B, tc.name + ': generated B' );
		assertReference( C0, tc.C0, tc.name + ': generated C0' );
	}
	const sa = store( A, tc.lda, ra, ca, layout );
	const sb = store( B, tc.ldb, rb, cb, layout );
	const sc = store( C0, tc.ldc, tc.M, tc.N, layout );
	base( TRANS[ tc.transa ], TRANS[ tc.transb ], tc.M, tc.N, tc.K, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( sa.buf.buffer ), sa.s1, sa.s2, sa.off, new Complex128Array( sb.buf.buffer ), sb.s1, sb.s2, sb.off, new Complex128( fromHex( tc.beta[ 0 ] ), fromHex( tc.beta[ 1 ] ) ), new Complex128Array( sc.buf.buffer ), sc.s1, sc.s2, sc.off ); // eslint-disable-line max-len
	const out = [];
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = 2 * ( sc.off + ( i * sc.s1 ) + ( j * sc.s2 ) );
			out.push( sc.buf[ p ], sc.buf[ p + 1 ] );
			sc.buf[ p ] = NaN;
			sc.buf[ p + 1 ] = NaN;
		}
	}
	for ( p = 0; p < sc.buf.length; p++ ) {
		assert.ok( Number.isNaN( sc.buf[ p ] ), tc.name + ' ' + layout + ': C storage outside the matrix is untouched' ); // eslint-disable-line max-len
	}
	return out;
}

/**
* Asserts that reference-order fixtures give gfortran's bits in every layout.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	let tc, k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		assertReference( runReference( tc, 'col' ), tc.C, tc.name + ' column-major' );
		assertReference( runReference( tc, 'row' ), tc.C, tc.name + ' row-major' );
		assertReference( runReference( tc, 'reversed' ), tc.C, tc.name + ' row-major, rows reversed' ); // eslint-disable-line max-len
		assertReference( runReference( tc, 'general' ), tc.C, tc.name + ' general strides' );
	}
}

test( 'zgemm: transa = no-transpose matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_nn_7x5x6, reforder_nn_6x6x9_beta0, reforder_nn_5x7x4_beta1, reforder_nt_7x5x6, reforder_nc_5x7x9, reforder_nn_3x3x2050, reforder_nc_5x4x1100_beta1, reforder_nt_4x5x1030_beta0, reforder_nn_17x13x33 ] ); // eslint-disable-line max-len
});

test( 'zgemm: transa = transpose or conjugate-transpose matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_tn_7x5x6, reforder_tt_5x7x9, reforder_tc_6x5x8_beta0, reforder_cn_7x6x5, reforder_ct_5x5x7, reforder_cc_7x7x9, reforder_cn_13x17x33 ] ); // eslint-disable-line max-len
});
