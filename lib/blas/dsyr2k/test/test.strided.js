/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyr2k from './../lib/strided.js';
const strided = dsyr2k;
import { assertReference, fromHex, toHex } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_n from './fixtures/upper_n.json' with { type: 'json' };
import lower_n from './fixtures/lower_n.json' with { type: 'json' };
import upper_t from './fixtures/upper_t.json' with { type: 'json' };
import lower_t from './fixtures/lower_t.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero_lower from './fixtures/alpha_zero_beta_zero_lower.json' with { type: 'json' };
import alpha_zero_beta_scale_upper from './fixtures/alpha_zero_beta_scale_upper.json' with { type: 'json' };
import alpha_zero_beta_scale_lower from './fixtures/alpha_zero_beta_scale_lower.json' with { type: 'json' };
import upper_n_beta_half from './fixtures/upper_n_beta_half.json' with { type: 'json' };
import lower_n_beta_zero from './fixtures/lower_n_beta_zero.json' with { type: 'json' };
import lower_n_beta_half from './fixtures/lower_n_beta_half.json' with { type: 'json' };
import k_zero_beta_scale from './fixtures/k_zero_beta_scale.json' with { type: 'json' };
import upper_t_beta_zero from './fixtures/upper_t_beta_zero.json' with { type: 'json' };
import lower_t_beta_zero from './fixtures/lower_t_beta_zero.json' with { type: 'json' };
import skip_upper_inf_a from './fixtures/skip_upper_inf_a.json' with { type: 'json' };
import skip_upper_nan_b from './fixtures/skip_upper_nan_b.json' with { type: 'json' };
import skip_lower_inf_b from './fixtures/skip_lower_inf_b.json' with { type: 'json' };
import skip_lower_nan_a from './fixtures/skip_lower_nan_a.json' with { type: 'json' };
import skip_signed_zero_upper from './fixtures/skip_signed_zero_upper.json' with { type: 'json' };
import skip_signed_zero_lower from './fixtures/skip_signed_zero_lower.json' with { type: 'json' };
import skip_alpha_inf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import skip_tiled_upper_inf from './fixtures/skip_tiled_upper_inf.json' with { type: 'json' };
import skip_tiled_lower_nan from './fixtures/skip_tiled_lower_nan.json' with { type: 'json' };
import k_zero_special_upper_n from './fixtures/k_zero_special_upper_n.json' with { type: 'json' };
import k_zero_special_lower_n from './fixtures/k_zero_special_lower_n.json' with { type: 'json' };
import k_zero_special_upper_t from './fixtures/k_zero_special_upper_t.json' with { type: 'json' };
import k_zero_special_lower_t from './fixtures/k_zero_special_lower_t.json' with { type: 'json' };
import reforder_un_9x7 from './fixtures/reforder_un_9x7.json' with { type: 'json' };
import reforder_ln_9x7 from './fixtures/reforder_ln_9x7.json' with { type: 'json' };
import reforder_un_13x17 from './fixtures/reforder_un_13x17.json' with { type: 'json' };
import reforder_ln_14x5 from './fixtures/reforder_ln_14x5.json' with { type: 'json' };
import reforder_un_6x3 from './fixtures/reforder_un_6x3.json' with { type: 'json' };
import reforder_ln_3x4 from './fixtures/reforder_ln_3x4.json' with { type: 'json' };
import reforder_un_12x9_zeros from './fixtures/reforder_un_12x9_zeros.json' with { type: 'json' };
import reforder_ln_13x9_zeros from './fixtures/reforder_ln_13x9_zeros.json' with { type: 'json' };
import reforder_ln_10x300 from './fixtures/reforder_ln_10x300.json' with { type: 'json' };
import reforder_un_9x260_zeros from './fixtures/reforder_un_9x260_zeros.json' with { type: 'json' };
import reforder_ut_10x9 from './fixtures/reforder_ut_10x9.json' with { type: 'json' };
import reforder_lt_13x17 from './fixtures/reforder_lt_13x17.json' with { type: 'json' };
import reforder_ut_9x5_zeros from './fixtures/reforder_ut_9x5_zeros.json' with { type: 'json' };
import reforder_lt_6x4_zeros from './fixtures/reforder_lt_6x4_zeros.json' with { type: 'json' };
import reforder_ut_negzero from './fixtures/reforder_ut_negzero.json' with { type: 'json' };
import reforder_lt_negzero from './fixtures/reforder_lt_negzero.json' with { type: 'json' };
import reforder_un_tile_negzero from './fixtures/reforder_un_tile_negzero.json' with { type: 'json' };
import reforder_ln_tile_negzero from './fixtures/reforder_ln_tile_negzero.json' with { type: 'json' };
import reforder_un_zsign from './fixtures/reforder_un_zsign.json' with { type: 'json' };
import reforder_ln_zsign from './fixtures/reforder_ln_zsign.json' with { type: 'json' };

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

/**
* Runs the `k_zero_special_*` Fortran cases: N = 3, K = 0, C (3x3) holding -0, Inf and NaN in both triangles, every alpha in {Inf, NaN, 2.5, -2.5} times every beta in {0, 1, 0.5, -1}, with C column-major and row-major.
*
* @private
* @param {string} uplo - triangle
* @param {string} trans - transpose operation
* @returns {Object} results: `col` and `row`, each the 16 C matrices concatenated in column-major order
*/
function kzero( uplo, trans ) {
	const alphas = [ Infinity, NaN, 2.5, -2.5 ];
	const betas = [ 0.0, 1.0, 0.5, -1.0 ];
	const init = [ -0.0, Infinity, NaN, NaN, Infinity, -0.0, 3.0, -0.0, 0.5 ];
	const col = [];
	const row = [];
	const A = new Float64Array( 9 );
	let C;
	let a;
	let b;
	let i;
	let j;
	for ( a = 0; a < alphas.length; a++ ) {
		for ( b = 0; b < betas.length; b++ ) {
			C = new Float64Array( init );
			strided( uplo, trans, 3, 0, alphas[ a ], A, 1, 3, 0, A, 1, 3, 0, betas[ b ], C, 1, 3, 0 ); // eslint-disable-line max-len
			for ( i = 0; i < 9; i++ ) {
				col.push( C[ i ] );
			}
			C = new Float64Array( 9 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					C[ ( i * 3 ) + j ] = init[ i + ( j * 3 ) ];
				}
			}
			strided( uplo, trans, 3, 0, alphas[ a ], A, 3, 1, 0, A, 3, 1, 0, betas[ b ], C, 3, 1, 0 ); // eslint-disable-line max-len
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					row.push( C[ ( i * 3 ) + j ] );
				}
			}
		}
	}
	return {
		'col': col,
		'row': row
	};
}

// TESTS //

test( 'dsyr2k: upper_N', function t() {
	const tc = upper_n;

	// A is 3x2 col-major, B is 3x2 col-major, C is 3x3
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: lower_N', function t() {
	const tc = lower_n;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'lower', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: upper_T', function t() {
	const tc = upper_t;

	// A is 2x3 col-major (K=2, N=3), B is 2x3 col-major
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'upper', 'transpose', 3, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: lower_T', function t() {
	const tc = lower_t;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'lower', 'transpose', 3, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 0, 0, 3, 4, 0, 5, 6, 7 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, B, 1, 3, 0, 2.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: beta_zero', function t() {
	const tc = beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: n_zero', function t() {

	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const C = new Float64Array( 1 );
	const result = dsyr2k( 'upper', 'no-transpose', 0, 2, 1.0, A, 1, 1, 0, B, 1, 1, 0, 1.0, C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
});

test( 'dsyr2k: alpha_zero_beta_zero', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 5, 0, 0, 6, 7, 0, 8, 9, 10 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: alpha_zero_beta_zero_lower', function t() {
	const tc = alpha_zero_beta_zero_lower;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 5, 6, 7, 0, 8, 9, 0, 0, 10 ] );
	dsyr2k( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: alpha_zero_beta_scale_upper', function t() {
	const tc = alpha_zero_beta_scale_upper;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 0, 0, 3, 4, 0, 5, 6, 7 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, B, 1, 3, 0, 3.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: alpha_zero_beta_scale_lower', function t() {
	const tc = alpha_zero_beta_scale_lower;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 3, 5, 0, 4, 6, 0, 0, 7 ] );
	dsyr2k( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, B, 1, 3, 0, 3.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: upper_N_beta_half', function t() {
	const tc = upper_n_beta_half;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: lower_N_beta_zero', function t() {
	const tc = lower_n_beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyr2k( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: lower_N_beta_half', function t() {
	const tc = lower_n_beta_half;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyr2k( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: k_zero_beta_scale', function t() {
	const tc = k_zero_beta_scale;
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 0, 0, 3, 4, 0, 5, 6, 7 ] );
	dsyr2k( 'upper', 'no-transpose', 3, 0, 1.0, A, 1, 3, 0, B, 1, 3, 0, 2.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: upper_T_beta_zero', function t() {
	const tc = upper_t_beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyr2k( 'upper', 'transpose', 3, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyr2k: lower_T_beta_zero', function t() {
	const tc = lower_t_beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyr2k( 'lower', 'transpose', 3, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'invalid', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'invalid', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', -1, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'strided: throws RangeError for negative K', function t() {
	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 3, -1, 1.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// The tiled kernel has full 4x4 register tiles, a diagonal-straddling scalar
// fringe, and row/column remainder loops; N=9..12 with K=7 exercises all of them in both triangles, both
// transpose modes, both storage orders, and both the beta=0 and beta!=0 paths.

/**
* Computes reference syr2k with plain loops (triangle only), in the reference's order of operations.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} trans - transpose mode
* @param {NonNegativeInteger} N - order of C
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar
* @param {Float64Array} A - first input matrix
* @param {integer} sa1 - stride of first dimension of `A`
* @param {integer} sa2 - stride of second dimension of `A`
* @param {Float64Array} B - second input matrix
* @param {integer} sb1 - stride of first dimension of `B`
* @param {integer} sb2 - stride of second dimension of `B`
* @param {number} beta - scalar
* @param {Float64Array} C - output matrix (mutated)
* @param {integer} sc1 - stride of first dimension of `C`
* @param {integer} sc2 - stride of second dimension of `C`
* @returns {Float64Array} `C`
*/
function naiveSyr2k( uplo, trans, N, K, alpha, A, sa1, sa2, B, sb1, sb2, beta, C, sc1, sc2 ) { // eslint-disable-line max-params
	let temp1, temp2, i0, i1, ic, i, j, l;
	const nt = ( trans === 'no-transpose' );
	const ar = ( nt ) ? sa1 : sa2;
	const ak = ( nt ) ? sa2 : sa1;
	const br = ( nt ) ? sb1 : sb2;
	const bk = ( nt ) ? sb2 : sb1;
	for ( j = 0; j < N; j++ ) {
		i0 = ( uplo === 'upper' ) ? 0 : j;
		i1 = ( uplo === 'upper' ) ? j : N - 1;
		if ( nt ) {
			// C(i,j) = beta*C(i,j) (0 for beta = 0), then C(i,j) = (C(i,j) + A(i,l)*TEMP1) + B(i,l)*TEMP2 for l in order:
			for ( i = i0; i <= i1; i++ ) {
				ic = ( i * sc1 ) + ( j * sc2 );
				C[ ic ] = ( beta === 0.0 ) ? 0.0 : beta * C[ ic ];
			}
			for ( l = 0; l < K; l++ ) {
				temp1 = alpha * B[ ( j * br ) + ( l * bk ) ];
				temp2 = alpha * A[ ( j * ar ) + ( l * ak ) ];
				for ( i = i0; i <= i1; i++ ) {
					ic = ( i * sc1 ) + ( j * sc2 );
					C[ ic ] = ( C[ ic ] + ( A[ ( i * ar ) + ( l * ak ) ] * temp1 ) ) + ( B[ ( i * br ) + ( l * bk ) ] * temp2 ); // eslint-disable-line max-len
				}
			}
		} else {
			for ( i = i0; i <= i1; i++ ) {
				temp1 = 0.0;
				temp2 = 0.0;
				for ( l = 0; l < K; l++ ) {
					temp1 += A[ ( i * ar ) + ( l * ak ) ] * B[ ( j * br ) + ( l * bk ) ]; // eslint-disable-line max-len
					temp2 += B[ ( i * br ) + ( l * bk ) ] * A[ ( j * ar ) + ( l * ak ) ]; // eslint-disable-line max-len
				}
				ic = ( i * sc1 ) + ( j * sc2 );
				C[ ic ] = ( beta === 0.0 ) ? ( alpha * temp1 ) + ( alpha * temp2 ) : ( ( beta * C[ ic ] ) + ( alpha * temp1 ) ) + ( alpha * temp2 ); // eslint-disable-line max-len
			}
		}
	}
	return C;
}

test( 'strided: tiled main loops + fringe + remainders (N=9..12, K=7, all uplo/trans, both layouts, beta=0 and beta!=0; transpose bit for bit)', function t() {
	let expected, trans, beta, uplo, act, sa1, sa2, sc1, sc2, An, Bn, Cn, bt;
	let lt, tr, up, RA, SA, i, N;
	const K = 7;
	const betas = [ 0.0, 0.3 ];
	const uplos = [ 'upper', 'lower' ];
	const layouts = [ 'col', 'row' ];
	for ( N = 9; N <= 12; N++ ) {
		for ( up = 0; up < 2; up++ ) {
			for ( tr = 0; tr < 2; tr++ ) {
				for ( lt = 0; lt < 2; lt++ ) {
					for ( bt = 0; bt < 2; bt++ ) {
						uplo = uplos[ up ];
						beta = betas[ bt ];
						trans = ( tr === 0 ) ? 'no-transpose' : 'transpose';
						RA = ( tr === 0 ) ? N : K;
						SA = ( tr === 0 ) ? K : N;
						sa1 = ( lt === 0 ) ? 1 : SA;
						sa2 = ( lt === 0 ) ? RA : 1;
						sc1 = ( lt === 0 ) ? 1 : N;
						sc2 = ( lt === 0 ) ? N : 1;
						An = new Float64Array( N * K );
						Bn = new Float64Array( N * K );
						for ( i = 0; i < An.length; i++ ) {
							An[ i ] = Math.sin( i + 1.0 );
							Bn[ i ] = Math.cos( ( 2.0 * i ) + 1.0 );
						}
						Cn = new Float64Array( N * N );
						for ( i = 0; i < Cn.length; i++ ) {
							Cn[ i ] = Math.cos( i + 0.5 );
						}
						act = new Float64Array( Cn );
						expected = naiveSyr2k( uplo, trans, N, K, 0.7, An, sa1, sa2, Bn, sa1, sa2, beta, Cn, sc1, sc2 ); // eslint-disable-line max-len
						strided( uplo, trans, N, K, 0.7, An, sa1, sa2, 0, Bn, sa1, sa2, 0, beta, act, sc1, sc2, 0 ); // eslint-disable-line max-len
						if ( tr === 0 ) {
							// No-transpose keeps its reordered sums (a considered divergence, ticket 0133): rounding error only...
							assertArrayClose( toArray( act ), toArray( expected ), 1.0e-12, N + ' ' + uplo + ' ' + trans + ' ' + layouts[ lt ] + ' beta=' + beta ); // eslint-disable-line max-len
							continue;
						}
						for ( i = 0; i < act.length; i++ ) {
							assert.ok( Object.is( act[ i ], expected[ i ] ), N + ' ' + uplo + ' ' + trans + ' ' + layouts[ lt ] + ' beta=' + beta + ' [' + i + ']: expected ' + expected[ i ] + ', got ' + act[ i ] ); // eslint-disable-line max-len
						}
					}
				}
			}
		}
	}
});

test( 'strided: leaves `C` unchanged when `K` is zero and `beta` is one', function t() {
	let i;

	const A = new Float64Array( 6 );
	const B = new Float64Array( 6 );
	const act = new Float64Array( 9 );
	for ( i = 0; i < act.length; i++ ) {
		act[ i ] = i + 1.0;
	}
	const expected = new Float64Array( act );

	strided( 'upper', 'no-transpose', 3, 0, 1.0, A, 1, 3, 0, B, 1, 3, 0, 1.0, act, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( act ), toArray( expected ), 1.0e-15, 'K=0 beta=1' );
});


// ZERO SKIPS (ticket 0156) //

/**
* Returns a column-major N-by-K matrix with `X(k,l) = f(k,l)` (one-based).
*
* @private
* @param {NonNegativeInteger} N - number of rows
* @param {NonNegativeInteger} K - number of columns
* @param {Function} f - element function
* @returns {Float64Array} matrix
*/
function fill( N, K, f ) {
	const X = new Float64Array( N * K );
	let k;
	let l;
	for ( l = 1; l <= K; l++ ) {
		for ( k = 1; k <= N; k++ ) {
			X[ ( k - 1 ) + ( ( l - 1 ) * N ) ] = f( k, l );
		}
	}
	return X;
}

/**
* Returns `A(k,l) = 0.125*(k+2l) - 0.75`.
*
* @private
* @param {integer} k - row (one-based)
* @param {integer} l - column (one-based)
* @returns {number} value
*/
function fa( k, l ) {
	return ( 0.125 * ( k + ( 2 * l ) ) ) - 0.75;
}

/**
* Returns `B(k,l) = 0.25*(2k-l) - 1`.
*
* @private
* @param {integer} k - row (one-based)
* @param {integer} l - column (one-based)
* @returns {number} value
*/
function fb( k, l ) {
	return ( 0.25 * ( ( 2 * k ) - l ) ) - 1.0;
}

/**
* Returns an array filled with `scale*(i+1)` or with a constant.
*
* @private
* @param {NonNegativeInteger} n - length
* @param {number} scale - scale factor
* @param {number} [value] - constant fill value
* @returns {Float64Array} array
*/
function ramp( n, scale, value ) {
	const out = new Float64Array( n );
	let i;
	for ( i = 0; i < n; i++ ) {
		out[ i ] = ( value === void 0 ) ? scale * ( i + 1 ) : value;
	}
	return out;
}

/**
* Returns a row-major copy of a column-major N-by-K matrix.
*
* @private
* @param {Float64Array} X - column-major matrix
* @param {NonNegativeInteger} N - number of rows
* @param {NonNegativeInteger} K - number of columns
* @returns {Float64Array} row-major matrix
*/
function rowMajor( X, N, K ) {
	const out = new Float64Array( N * K );
	let i;
	let l;
	for ( i = 0; i < N; i++ ) {
		for ( l = 0; l < K; l++ ) {
			out[ ( i * K ) + l ] = X[ i + ( l * N ) ];
		}
	}
	return out;
}

/**
* Asserts that doubles match a Fortran fixture's IEEE bit patterns bit for bit (signed zeros included) in both test modes; any NaN matches any NaN.
*
* @private
* @param {Collection<number>} actual - actual values
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertBits( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( Number.isNaN( actual[ i ] ) && Number.isNaN( fromHex( expected[ i ] ) ) ) {
			continue;
		}
		assert.equal( toHex( actual[ i ] ), expected[ i ].toUpperCase(), msg + '[' + i + ']' );
	}
}

test( 'dsyr2k: skip_upper_inf_a (a zero A(j,l) and B(j,l) skip an Inf in A(i,l))', function t() {
	const A = new Float64Array( [ Infinity, 0, 2, 0, 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 1, 1, 1, 0, 2, 1, 0, 1 ] );
	const C = ramp( 16, 0.5 );
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, B, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertReference( C, skip_upper_inf_a.c, 'c' );
});

test( 'dsyr2k: skip_upper_nan_b', function t() {
	const A = new Float64Array( [ 1, 0, 3, 0, 1, 2, 3, 4 ] );
	const B = new Float64Array( [ NaN, 0, 2, 0, 2, 1, 0, 1 ] );
	const C = ramp( 16, 0.5 );
	strided( 'upper', 'no-transpose', 4, 2, 2.0, A, 1, 4, 0, B, 1, 4, 0, 0.5, C, 1, 4, 0 );
	assertReference( C, skip_upper_nan_b.c, 'c' );
});

test( 'dsyr2k: skip_lower_inf_b', function t() {
	const A = new Float64Array( [ 0, 2, 0, 1, 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 0, 1, 0, Infinity, 2, 1, 0, 1 ] );
	const C = ramp( 16, 0.5 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, B, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertReference( C, skip_lower_inf_b.c, 'c' );
});

test( 'dsyr2k: skip_lower_nan_a (beta = 0)', function t() {
	const A = new Float64Array( [ 1, 2, 3, 4, 0, 2, 0, NaN ] );
	const B = new Float64Array( [ 1, 0, 1, 2, 0, 1, 0, 3 ] );
	const C = ramp( 16, 0.5 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, B, 1, 4, 0, 0.0, C, 1, 4, 0 );
	assertReference( C, skip_lower_nan_a.c, 'c' );
});

test( 'dsyr2k: skip_alpha_inf (no TEMP is formed for a zero A(j,l) and B(j,l))', function t() {
	const A = new Float64Array( [ 1, 0, 2 ] );
	const B = new Float64Array( [ 1, 0, 1 ] );
	const C = ramp( 9, 0.5 );
	strided( 'upper', 'no-transpose', 3, 1, Infinity, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertReference( C, skip_alpha_inf.c, 'c' );
});

test( 'dsyr2k: skip_tiled_upper_inf (N = 9, column- and row-major)', function t() {
	const A = fill( 9, 3, fa );
	const B = fill( 9, 3, fb );
	A[ 9 ] = Infinity;
	A[ 13 ] = 0.0;
	B[ 13 ] = 0.0;
	A[ 15 ] = 0.0;
	B[ 15 ] = 0.0;
	let C = ramp( 81, 0.25 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, A, 1, 9, 0, B, 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_upper_inf.c, 'c' );

	C = ramp( 81, 0.25 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, rowMajor( A, 9, 3 ), 3, 1, 0, rowMajor( B, 9, 3 ), 3, 1, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_upper_inf.c, 'c (row-major A and B)' );
});

test( 'dsyr2k: skip_tiled_lower_nan (N = 9)', function t() {
	const A = fill( 9, 3, fa );
	const B = fill( 9, 3, fb );
	B[ 26 ] = NaN;
	A[ 19 ] = 0.0;
	B[ 19 ] = 0.0;
	A[ 23 ] = 0.0;
	B[ 23 ] = 0.0;
	const C = ramp( 81, 0.25 );
	strided( 'lower', 'no-transpose', 9, 3, 0.5, A, 1, 9, 0, B, 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_lower_nan.c, 'c' );
});

test( 'dsyr2k: skip_signed_zero_upper (zero results carry the sign reference BLAS gives them)', function t() {
	const A = new Float64Array( [ 1, 0, 2, 0, 3, -0, -1, 0 ] );
	const B = new Float64Array( [ 2, -0, 1, 0, -1, 0, 1, -0 ] );
	const C = ramp( 16, 0, -0.0 );
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, B, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertBits( C, skip_signed_zero_upper.c, 'c' );
});

test( 'dsyr2k: skip_signed_zero_lower', function t() {
	const A = new Float64Array( [ 0, 1, -0, 2, 0, -3, 0, 1 ] );
	const B = new Float64Array( [ -0, 2, 0, 1, 0, 1, 0, -2 ] );
	const C = ramp( 16, 0, -0.0 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, B, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertBits( C, skip_signed_zero_lower.c, 'c' );
});

test( 'dsyr2k: skip_upper_inf_a with padded storage (the fallback leaves everything outside the triangle alone)', function t() {
	const A = new Float64Array( 15 ).fill( 7.0 );
	const B = new Float64Array( 15 ).fill( 5.0 );
	const C = new Float64Array( 25 ).fill( 99.0 );
	const ra = [ Infinity, 0, 2, 0, 1, 2, 3, 4 ];
	const rb = [ 1, 1, 1, 0, 2, 1, 0, 1 ];
	const out = new Float64Array( 16 );
	let i;
	let j;
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			A[ i + ( j * 5 ) ] = ra[ i + ( j * 4 ) ];
			B[ i + ( j * 5 ) ] = rb[ i + ( j * 4 ) ];
		}
	}
	for ( j = 0; j < 4; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			C[ i + ( j * 5 ) ] = 0.5 * ( i + ( j * 4 ) + 1 );
		}
	}
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 5, 0, B, 1, 5, 0, 1.0, C, 1, 5, 0 );
	for ( j = 0; j < 4; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			out[ i + ( j * 4 ) ] = C[ i + ( j * 5 ) ];
		}
		assert.strictEqual( C[ 4 + ( j * 5 ) ], 99.0, 'padding row, column ' + j );
	}
	for ( i = 20; i < 25; i++ ) {
		assert.strictEqual( C[ i ], 99.0, 'padding column [' + i + ']' );
	}
	assertReference( out, skip_upper_inf_a.c, 'c' );
});

test( 'dsyr2k: k_zero_special_upper_n (K = 0: C = beta*C on the triangle)', function t() {
	const out = kzero( 'upper', 'no-transpose' );
	assertBits( out.col, k_zero_special_upper_n.c, 'column-major' );
	assertBits( out.row, k_zero_special_upper_n.c, 'row-major' );
});

test( 'dsyr2k: k_zero_special_upper_t (K = 0: the reference forms (beta*C +) alpha*0 + alpha*0)', function t() {
	const out = kzero( 'upper', 'transpose' );
	assertBits( out.col, k_zero_special_upper_t.c, 'column-major' );
	assertBits( out.row, k_zero_special_upper_t.c, 'row-major' );
});

test( 'dsyr2k: k_zero_special_lower_n (K = 0: C = beta*C on the triangle)', function t() {
	const out = kzero( 'lower', 'no-transpose' );
	assertBits( out.col, k_zero_special_lower_n.c, 'column-major' );
	assertBits( out.row, k_zero_special_lower_n.c, 'row-major' );
});

test( 'dsyr2k: k_zero_special_lower_t (K = 0: the reference forms (beta*C +) alpha*0 + alpha*0)', function t() {
	const out = kzero( 'lower', 'transpose' );
	assertBits( out.col, k_zero_special_lower_t.c, 'column-major' );
	assertBits( out.row, k_zero_special_lower_t.c, 'row-major' );
});


// REFERENCE ORDER (ticket 0133) //

/**
* Returns `n` values from the Fortran test's generator (`fill` in test/fortran/test_dsyr2k.f90): magnitudes 2^-12..2^12, near-cancelling +-(1 + k*2^-30), and with `zeros` about one in five values an exact zero.
*
* @private
* @param {NonNegativeInteger} n - number of values
* @param {Object} st - generator state (`st.seed` is updated)
* @param {boolean} zeros - boolean indicating whether to include exact zeros
* @returns {Array<number>} values
*/
function gen( n, st, zeros ) {
	let s, u, k;
	const out = [];
	for ( k = 1; k <= n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		if ( zeros && Math.floor( s / 11 ) % 5 === 0 ) {
			out.push( 0.0 );
			continue;
		}
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out.push( ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 ) );
			break;
		case 1:
			out.push( 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) ) );
			break;
		case 2:
			out.push( -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) ) );
			break;
		default:
			out.push( u - 0.5 );
		}
	}
	return out;
}

/**
* Returns a reference-order fixture's inputs: regenerated from its seed when it has one (and checked against the printed inputs when those are present), else the printed inputs.
*
* @private
* @param {Object} tc - fixture
* @returns {Object} inputs: `A` and `B` (column-major, leading dimension `tc.lda`), `C0` (column-major N-by-N), `nra` and `nca` (the shape of `A` and `B`)
*/
function inputs( tc ) {
	const nra = ( tc.trans === 'N' ) ? tc.N : tc.K;
	const nca = ( tc.trans === 'N' ) ? tc.K : tc.N;
	const st = {
		'seed': tc.seed
	};
	if ( tc.seed === void 0 ) {
		return {
			'A': tc.A.map( fromHex ),
			'B': tc.B.map( fromHex ),
			'C0': tc.C0.map( fromHex ),
			'nra': nra,
			'nca': nca
		};
	}
	const out = {
		'A': gen( tc.lda * nca, st, tc.zeros === 1 ),
		'B': gen( tc.lda * nca, st, tc.zeros === 1 ),
		'C0': gen( tc.N * tc.N, st, tc.zeros === 1 ),
		'nra': nra,
		'nca': nca
	};
	if ( tc.A !== void 0 ) {
		assertBits( out.A, tc.A, tc.name + ': regenerated A' );
		assertBits( out.B, tc.B, tc.name + ': regenerated B' );
		assertBits( out.C0, tc.C0, tc.name + ': regenerated C0' );
	}
	return out;
}

/**
* Copies a column-major R-by-S matrix into strided storage.
*
* @private
* @param {Array<number>} src - column-major values (leading dimension `ld`)
* @param {NonNegativeInteger} ld - leading dimension of `src`
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} S - number of columns
* @param {Float64Array} dst - destination
* @param {integer} s1 - stride of the first dimension of `dst`
* @param {integer} s2 - stride of the second dimension of `dst`
* @param {NonNegativeInteger} o - index offset for `dst`
*/
function place( src, ld, R, S, dst, s1, s2, o ) {
	let i;
	let j;
	for ( j = 0; j < S; j++ ) {
		for ( i = 0; i < R; i++ ) {
			dst[ o + ( i * s1 ) + ( j * s2 ) ] = src[ i + ( j * ld ) ];
		}
	}
}

/**
* Runs a reference-order fixture with `A`, `B` and `C` stored in a given layout and returns `C` as a column-major N-by-N array (both triangles), after checking that no storage outside the logical `C` changed.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'general'` (non-unit strides of mixed sign, with offsets) or `'padded'` (column-major with offsets and padded leading dimensions)
* @param {number} pad - value of the storage around the matrices
* @returns {Float64Array} `C`
*/
function runReference( tc, layout, pad ) {
	let sa1, sa2, oa, sb1, sb2, ob, sc1, sc2, oc, A, B, C, C0, i, j;
	const inp = inputs( tc );
	const N = tc.N;
	const nra = inp.nra;
	const nca = inp.nca;
	const out = new Float64Array( N * N );
	if ( layout === 'col' ) {
		sa1 = 1; sa2 = tc.lda; oa = 0;
		sb1 = 1; sb2 = tc.lda; ob = 0;
		sc1 = 1; sc2 = N; oc = 0;
	} else if ( layout === 'row' ) {
		sa1 = nca; sa2 = 1; oa = 0;
		sb1 = nca; sb2 = 1; ob = 0;
		sc1 = N; sc2 = 1; oc = 0;
	} else if ( layout === 'general' ) {
		sa1 = -2; sa2 = ( 2 * nra ) + 3; oa = 1 + ( 2 * ( nra - 1 ) );
		sb1 = nca + 1; sb2 = -1; ob = 2 + ( nca - 1 );
		sc1 = 3; sc2 = -( ( 3 * N ) + 1 ); oc = 2 + ( ( ( 3 * N ) + 1 ) * ( N - 1 ) );
	} else {
		sa1 = 1; sa2 = nra + 2; oa = 3;
		sb1 = 1; sb2 = nra + 1; ob = 2;
		sc1 = 1; sc2 = N + 3; oc = 4;
	}
	A = new Float64Array( oa + ( Math.abs( sa1 ) * nra ) + ( Math.abs( sa2 ) * nca ) + 2 ).fill( pad );
	B = new Float64Array( ob + ( Math.abs( sb1 ) * nra ) + ( Math.abs( sb2 ) * nca ) + 2 ).fill( pad );
	C = new Float64Array( oc + ( Math.abs( sc1 ) * N ) + ( Math.abs( sc2 ) * N ) + 2 ).fill( pad );
	place( inp.A, tc.lda, nra, nca, A, sa1, sa2, oa );
	place( inp.B, tc.lda, nra, nca, B, sb1, sb2, ob );
	place( inp.C0, N, N, N, C, sc1, sc2, oc );
	C0 = new Float64Array( C );
	strided( ( tc.uplo === 'U' ) ? 'upper' : 'lower', ( tc.trans === 'N' ) ? 'no-transpose' : 'transpose', N, tc.K, fromHex( tc.alpha[ 0 ] ), A, sa1, sa2, oa, B, sb1, sb2, ob, fromHex( tc.beta[ 0 ] ), C, sc1, sc2, oc ); // eslint-disable-line max-len
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out[ i + ( j * N ) ] = C[ oc + ( i * sc1 ) + ( j * sc2 ) ];
			C0[ oc + ( i * sc1 ) + ( j * sc2 ) ] = C[ oc + ( i * sc1 ) + ( j * sc2 ) ];
		}
	}
	assertBits( C, Array.from( C0, toHex ), tc.name + ' ' + layout + ': storage outside C' );
	return out;
}

/**
* Asserts that a no-transpose result is within rounding error of the reference's (the kernel's considered divergence, ticket 0133): each stored element within `2*(2K+4)*eps` times `|beta*C0(i,j)| + |alpha|*sum_l( |A(i,l)*B(j,l)| + |B(i,l)*A(j,l)| )` of the fixture, a zero (in either result) bit for bit, sign included, and the other triangle bit for bit.
*
* @private
* @param {Float64Array} actual - column-major N-by-N result
* @param {Object} tc - fixture
* @param {string} msg - assertion message
*/
function assertBackward( actual, tc, msg ) {
	let bound, e, s, i, j, l;
	const inp = inputs( tc );
	const N = tc.N;
	const K = tc.K;
	const ld = tc.lda;
	const alpha = Math.abs( fromHex( tc.alpha[ 0 ] ) );
	const beta = fromHex( tc.beta[ 0 ] );
	const tol = 2.0 * ( ( 2 * K ) + 4 ) * Math.pow( 2.0, -53 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			e = fromHex( tc.C[ i + ( j * N ) ] );
			if ( ( tc.uplo === 'U' ) ? i > j : i < j ) {
				assert.equal( toHex( actual[ i + ( j * N ) ] ), tc.C[ i + ( j * N ) ].toUpperCase(), msg + ' (other triangle) [' + i + ',' + j + ']' ); // eslint-disable-line max-len
				continue;
			}
			s = 0.0;
			for ( l = 0; l < K; l++ ) {
				s += Math.abs( inp.A[ i + ( l * ld ) ] * inp.B[ j + ( l * ld ) ] ) + Math.abs( inp.B[ i + ( l * ld ) ] * inp.A[ j + ( l * ld ) ] ); // eslint-disable-line max-len
			}
			if ( e === 0.0 || actual[ i + ( j * N ) ] === 0.0 ) {
				assert.equal( toHex( actual[ i + ( j * N ) ] ), tc.C[ i + ( j * N ) ].toUpperCase(), msg + ' (zero) [' + i + ',' + j + ']' ); // eslint-disable-line max-len
				continue;
			}
			bound = tol * ( ( ( beta === 0.0 ) ? 0.0 : Math.abs( beta * inp.C0[ i + ( j * N ) ] ) ) + ( alpha * s ) );
			assert.ok( Math.abs( actual[ i + ( j * N ) ] - e ) <= bound, msg + ' [' + i + ',' + j + ']: expected ' + e + ', got ' + actual[ i + ( j * N ) ] + ' (bound ' + bound + ')' ); // eslint-disable-line max-len
		}
	}
}

/**
* Asserts that reference-order fixtures give the reference's result in column-major, row-major, general-stride and padded layouts (NaN padding, and finite padding that a dropped offset could not hide behind a non-finite fallback): bit for bit, or (no-transpose) within rounding error.
*
* @private
* @param {Array<Object>} cases - fixtures
* @param {boolean} exact - boolean indicating whether to compare bit for bit
*/
function checkLayouts( cases, exact ) {
	let tc, k, L;
	const layouts = [ 'col', 'row', 'general', 'padded' ];
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		for ( L = 0; L < layouts.length; L++ ) {
			if ( exact ) {
				assertBits( runReference( tc, layouts[ L ], ( L === 3 ) ? 0.5 : NaN ), tc.C, tc.name + ' ' + layouts[ L ] );
			} else {
				assertBackward( runReference( tc, layouts[ L ], ( L === 3 ) ? 0.5 : NaN ), tc, tc.name + ' ' + layouts[ L ] );
			}
		}
	}
}

test( 'dsyr2k: no-transpose agrees with reference BLAS to within rounding error in every layout, and zero results bit for bit (a considered divergence: reordered sums round differently, ticket 0133)', function t() {
	checkLayouts( [ reforder_un_9x7, reforder_ln_9x7, reforder_un_13x17, reforder_ln_14x5, reforder_un_6x3, reforder_ln_3x4, reforder_un_12x9_zeros, reforder_ln_13x9_zeros, reforder_ln_10x300, reforder_un_9x260_zeros, reforder_un_tile_negzero, reforder_ln_tile_negzero ], false ); // eslint-disable-line max-len
});

test( 'dsyr2k: no-transpose matches reference BLAS bit for bit in every layout when every product and sum is exact (the signs of zero results follow the order and skip of reference BLAS)', function t() {
	checkLayouts( [ reforder_un_zsign, reforder_ln_zsign, reforder_un_tile_negzero, reforder_ln_tile_negzero ], true );
});

test( 'dsyr2k: transpose matches reference BLAS bit for bit in every layout (with beta = 0, C = alpha*TEMP1 + alpha*TEMP2 keeps the sign of a zero)', function t() {
	checkLayouts( [ reforder_ut_10x9, reforder_lt_13x17, reforder_ut_9x5_zeros, reforder_lt_6x4_zeros, reforder_ut_negzero, reforder_lt_negzero ], true ); // eslint-disable-line max-len
});
