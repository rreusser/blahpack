/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import dgemm from './../lib/strided.js';
const stridedFn = dgemm;

// FIXTURES //

import basic_nn from './fixtures/basic_nn.json' with { type: 'json' };
import tn from './fixtures/tn.json' with { type: 'json' };
import nt from './fixtures/nt.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_beta from './fixtures/alpha_beta.json' with { type: 'json' };
import nonsquare from './fixtures/nonsquare.json' with { type: 'json' };
import tt from './fixtures/tt.json' with { type: 'json' };
import k_zero_nn from './fixtures/k_zero_nn.json' with { type: 'json' };
import k_zero_tn from './fixtures/k_zero_tn.json' with { type: 'json' };
import k_zero_nt from './fixtures/k_zero_nt.json' with { type: 'json' };
import k_zero_tt from './fixtures/k_zero_tt.json' with { type: 'json' };
import reforder_nn_133x6x300 from './fixtures/reforder_nn_133x6x300.json' with { type: 'json' };
import reforder_nn_5x6x600 from './fixtures/reforder_nn_5x6x600.json' with { type: 'json' };
import reforder_nn_6x7x5_beta1 from './fixtures/reforder_nn_6x7x5_beta1.json' with { type: 'json' };
import reforder_nn_7x5x6 from './fixtures/reforder_nn_7x5x6.json' with { type: 'json' };
import reforder_nn_9x9x9_beta0 from './fixtures/reforder_nn_9x9x9_beta0.json' with { type: 'json' };
import reforder_nt_6x5x513_beta0 from './fixtures/reforder_nt_6x5x513_beta0.json' with { type: 'json' };
import reforder_nt_20x9x260_beta1 from './fixtures/reforder_nt_20x9x260_beta1.json' with { type: 'json' };
import reforder_nt_6x70x9 from './fixtures/reforder_nt_6x70x9.json' with { type: 'json' };
import reforder_nt_7x6x9 from './fixtures/reforder_nt_7x6x9.json' with { type: 'json' };
import reforder_tn_133x5x300 from './fixtures/reforder_tn_133x5x300.json' with { type: 'json' };
import reforder_tn_5x6x256_beta0 from './fixtures/reforder_tn_5x6x256_beta0.json' with { type: 'json' };
import reforder_tn_5x6x600 from './fixtures/reforder_tn_5x6x600.json' with { type: 'json' };
import reforder_tn_6x6x5_beta0 from './fixtures/reforder_tn_6x6x5_beta0.json' with { type: 'json' };
import reforder_tn_7x5x6 from './fixtures/reforder_tn_7x5x6.json' with { type: 'json' };
import reforder_tt_5x70x300_beta0 from './fixtures/reforder_tt_5x70x300_beta0.json' with { type: 'json' };
import reforder_tt_5x9x7_beta1 from './fixtures/reforder_tt_5x9x7_beta1.json' with { type: 'json' };
import reforder_tt_6x5x512 from './fixtures/reforder_tt_6x5x512.json' with { type: 'json' };
import reforder_tt_6x5x513_beta1 from './fixtures/reforder_tt_6x5x513_beta1.json' with { type: 'json' };
import reforder_tt_9x7x8 from './fixtures/reforder_tt_9x7x8.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that an array equals the expected values exactly.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	assert.deepStrictEqual( Array.from( actual ), expected, msg );
}

/**
* Runs the `k_zero_*` Fortran cases: M = 2, N = 3, K = 0, C (2x3) holding -0, Inf and NaN, every alpha in {Inf, NaN, 2.5, -2.5} times every beta in {0, 1, 0.5, -1}, with C column-major and row-major.
*
* @private
* @param {string} transa - transpose operation for A
* @param {string} transb - transpose operation for B
* @returns {Object} results: `col` and `row`, each the 16 C matrices concatenated in column-major order
*/
function kzero( transa, transb ) {
	const alphas = [ Infinity, NaN, 2.5, -2.5 ];
	const betas = [ 0.0, 1.0, 0.5, -1.0 ];
	const init = [ -0.0, Infinity, NaN, 3.0, -0.0, -2.0 ];
	const col = [];
	const row = [];
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	let C;
	let a;
	let b;
	let i;
	let j;
	for ( a = 0; a < alphas.length; a++ ) {
		for ( b = 0; b < betas.length; b++ ) {
			C = new Float64Array( init );
			dgemm( transa, transb, 2, 3, 0, alphas[ a ], A, 1, 2, 0, B, 1, 3, 0, betas[ b ], C, 1, 2, 0 ); // eslint-disable-line max-len
			for ( i = 0; i < 6; i++ ) {
				col.push( C[ i ] );
			}
			C = new Float64Array( 6 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 2; i++ ) {
					C[ ( i * 3 ) + j ] = init[ i + ( j * 2 ) ];
				}
			}
			dgemm( transa, transb, 2, 3, 0, alphas[ a ], A, 2, 1, 0, B, 3, 1, 0, betas[ b ], C, 3, 1, 0 ); // eslint-disable-line max-len
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 2; i++ ) {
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

test( 'dgemm: k_zero_nn (K = 0: C = beta*C, alpha unused)', function t() {
	const out = kzero( 'no-transpose', 'no-transpose' );
	assertReference( out.col, k_zero_nn.c, 'column-major' );
	assertReference( out.row, k_zero_nn.c, 'row-major' );
});

test( 'dgemm: k_zero_tn (K = 0: the reference forms alpha*0 + beta*C)', function t() {
	const out = kzero( 'transpose', 'no-transpose' );
	assertReference( out.col, k_zero_tn.c, 'column-major' );
	assertReference( out.row, k_zero_tn.c, 'row-major' );
});

test( 'dgemm: k_zero_nt (K = 0: C = beta*C, alpha unused)', function t() {
	const out = kzero( 'no-transpose', 'transpose' );
	assertReference( out.col, k_zero_nt.c, 'column-major' );
	assertReference( out.row, k_zero_nt.c, 'row-major' );
});

test( 'dgemm: k_zero_tt (K = 0: the reference forms alpha*0 + beta*C)', function t() {
	let out = kzero( 'transpose', 'transpose' );
	assertReference( out.col, k_zero_tt.c, 'column-major' );
	assertReference( out.row, k_zero_tt.c, 'row-major' );

	// 'conjugate-transpose' is 'transpose' for real data:
	out = kzero( 'conjugate-transpose', 'conjugate-transpose' );
	assertReference( out.col, k_zero_tt.c, 'column-major' );
});

test( 'dgemm: K = 0 writes only the M x N elements of C, not its padding', function t() {
	const tr = [ 'no-transpose', 'transpose' ];
	const betas = [ 0.5, 0.0 ];
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	let msg;
	let C;
	let a;
	let b;
	let k;
	let i;
	for ( a = 0; a < 2; a++ ) {
		for ( b = 0; b < 2; b++ ) {
			for ( k = 0; k < 2; k++ ) {
				msg = tr[ a ] + '/' + tr[ b ] + ', beta = ' + betas[ k ];

				// C is 2x3 column-major with leading dimension 3; row 2 is padding:
				C = new Float64Array( [ 1.0, 2.0, 7.0, 3.0, 4.0, 7.0, 5.0, 6.0, 7.0 ] );
				dgemm( tr[ a ], tr[ b ], 2, 3, 0, 2.5, A, 1, 2, 0, B, 1, 2, 0, betas[ k ], C, 1, 3, 0 ); // eslint-disable-line max-len
				for ( i = 0; i < 3; i++ ) {
					assert.equal( C[ ( 3 * i ) + 2 ], 7.0, msg + ': padding' );
				}
				assertArrayEqual( [ C[ 0 ], C[ 1 ], C[ 3 ], C[ 4 ], C[ 6 ], C[ 7 ] ], [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ].map( ( v ) => v * betas[ k ] ), msg ); // eslint-disable-line max-len
			}
		}
	}
});

// All matrices stored column-major: strideA1=1, strideA2=LDA (number of rows)

test( 'dgemm: basic N,N 2x2', function t() {
	const tc = basic_nn;

	// A = [1 3; 2 4] col-major, B = [5 7; 6 8] col-major
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( 4 );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'basic_nn' );
});

test( 'dgemm: T,N transpose A', function t() {
	const tc = tn;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( 4 );
	dgemm( 'transpose', 'no-transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'tn' );
});

test( 'dgemm: N,T transpose B', function t() {
	const tc = nt;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 7, 6, 8 ] );
	const C = new Float64Array( 4 );
	dgemm( 'no-transpose', 'transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'nt' );
});

test( 'dgemm: alpha=0 just scales C by beta', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 7, 6, 8 ] );
	const C = new Float64Array( [ 1, 2, 3, 4 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 0.0, A, 1, 2, 0, B, 1, 2, 0, 2.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'alpha_zero' );
});

test( 'dgemm: beta=0 overwrites C', function t() {
	const tc = beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( [ 999, 999, 999, 999 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'beta_zero' );
});

test( 'dgemm: M=0 quick return', function t() {
	const C = new Float64Array( [ 99 ] );
	dgemm( 'no-transpose', 'no-transpose', 0, 2, 2, 1.0, new Float64Array( 4 ), 1, 1, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, C, 1, 1, 0 ); // eslint-disable-line max-len

	// C should be unchanged
	assert.strictEqual( C[ 0 ], 99 );
});

test( 'dgemm: alpha and beta scaling', function t() {
	const tc = alpha_beta;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( [ 1, 1, 1, 1 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0, 3.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'alpha_beta' );
});

test( 'dgemm: non-square M=3, N=2, K=2', function t() {
	const tc = nonsquare;

	// A is 3x2: [1,2,3,4,5,6], B is 2x2: identity [1,0,0,1]
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const C = new Float64Array( 6 );
	dgemm( 'no-transpose', 'no-transpose', 3, 2, 2, 1.0, A, 1, 3, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'nonsquare' );
});

test( 'dgemm: T,T both transposed', function t() {
	const tc = tt;
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( 4 );
	dgemm( 'transpose', 'transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, tc.C, 'tt' );
});

test( 'dgemm: N=0 quick return', function t() {
	const C = new Float64Array( [ 99 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 0, 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( C[ 0 ], 99 );
});

test( 'dgemm: alpha=0 beta=0 zeros C', function t() {
	const C = new Float64Array( [ 10, 20, 30, 40 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 0.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, [ 0, 0, 0, 0 ], 'alpha0_beta0' );
});

test( 'dgemm: K=0 and beta=1 quick return', function t() {
	const C = new Float64Array( [ 10, 20, 30, 40 ] );
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 0, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 1.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( C[ 0 ], 10 );
	assert.strictEqual( C[ 1 ], 20 );
});

test( 'dgemm: beta=1 does not scale C', function t() {
	// Test the beta===1.0 branch (no scaling loop)
	const A = new Float64Array( [ 1, 0, 0, 1 ] ); // identity
	const B = new Float64Array( [ 2, 0, 0, 2 ] );
	const C = new Float64Array( [ 1, 1, 1, 1 ] );

	// C = 1.0 * I * B + 1.0 * C = B + C
	dgemm( 'no-transpose', 'no-transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( C, [ 3, 1, 1, 3 ], 'beta_one' );
});

test( 'dgemm: T,N with beta!=0 (lines 130-131)', function t() {
	// Transa = 'transpose', transb = 'no-transpose', beta=2.0 -> exercises the else (beta!=0) branch in T,N path // eslint-disable-line max-len
	const A = new Float64Array( [ 1, 2, 3, 4 ] ); // 2x2 col-major
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( [ 1, 1, 1, 1 ] );
	dgemm( 'transpose', 'no-transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 2.0, C, 1, 2, 0 ); // eslint-disable-line max-len

	// C = alpha * A^T * B + beta * C_old

	// A^T*B: [17 23; 39 53]

	// C = 1*[17 23; 39 53] + 2*[1 1; 1 1] = [19 25; 41 55]
	assertArrayEqual( C, [ 19, 41, 25, 55 ], 'tn_beta_nonzero' );
});

test( 'dgemm: N,T with beta!=0,!=1 (lines 146-151)', function t() {
	// Transa = 'no-transpose', transb = 'transpose', beta=0.5 -> exercises the else if (beta!==1.0) scaling in N,T path // eslint-disable-line max-len
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( [ 10, 10, 10, 10 ] );
	dgemm( 'no-transpose', 'transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 2, 0 ); // eslint-disable-line max-len

	// A*B^T: [1*5+3*6, 2*5+4*6; 1*7+3*8, 2*7+4*8] = [23 34; 31 46]

	// Wait, B in col-major is [5 7; 6 8], B^T = [5 6; 7 8]

	// C = A*B^T + 0.5*C_old: A=[1 3;2 4], B^T=[5 6;7 8]

	// AB^T: [1*5+3*7, 1*6+3*8; 2*5+4*7, 2*6+4*8] = [26 30; 38 44]

	// C = [26+5, 38+5, 30+5, 44+5] = [31, 43, 35, 49]
	assertArrayEqual( C, [ 31, 43, 35, 49 ], 'nt_beta_half' );
});

test( 'dgemm: T,T with beta!=0 (lines 179-180)', function t() {
	// Transa = 'transpose', transb = 'transpose', beta=3.0 -> exercises the else (beta!=0) branch in T,T path // eslint-disable-line max-len
	const A = new Float64Array( [ 1, 2, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	const C = new Float64Array( [ 1, 1, 1, 1 ] );
	dgemm( 'transpose', 'transpose', 2, 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 3.0, C, 1, 2, 0 ); // eslint-disable-line max-len

	// A^T = [1 2; 3 4], B^T = [5 6; 7 8]

	// A^T*B^T: [1*5+2*7, 1*6+2*8; 3*5+4*7, 3*6+4*8] = [19 22; 43 50]

	// C = [19+3, 43+3, 22+3, 50+3] = [22, 46, 25, 53]
	assertArrayEqual( C, [ 22, 46, 25, 53 ], 'tt_beta_nonzero' );
});

// strided validation tests

test( 'dgemm: strided throws TypeError for invalid transa', function t() {
	assert.throws( function throws() {
		stridedFn( 'invalid', 'no-transpose', 2, 2, 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dgemm: strided throws TypeError for invalid transb', function t() {
	assert.throws( function throws() {
		stridedFn( 'no-transpose', 'invalid', 2, 2, 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dgemm: strided throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		stridedFn( 'no-transpose', 'no-transpose', -1, 2, 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dgemm: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		stridedFn( 'no-transpose', 'no-transpose', 2, -1, 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dgemm: strided throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		stridedFn( 'no-transpose', 'no-transpose', 2, 2, -1, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, 0.0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});


// Reference order (ticket 0133): every layout of the same logical matrices gives gfortran's bits.

var TRANS = {
	'N': 'no-transpose',
	'T': 'transpose'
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
* Copies a column-major matrix (leading dimension `ld`) into new NaN-poisoned storage of a given layout.
*
* @private
* @param {Float64Array} src - column-major source
* @param {PositiveInteger} ld - leading dimension of `src`
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Object} `{ buf, s1, s2, off }`
*/
function store( src, ld, rows, cols, layout ) {
	let off, s1, s2, i, j;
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
	const buf = new Float64Array( off + 1 + ( Math.abs( s1 ) * rows ) + ( Math.abs( s2 ) * cols ) ).fill( NaN ); // eslint-disable-line max-len
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			buf[ off + ( i * s1 ) + ( j * s2 ) ] = src[ i + ( j * ld ) ];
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
* @returns {Array<number>} the M x N result, column-major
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
	const A = fill( tc.lda * ca, st );
	const B = fill( tc.ldb * cb, st );
	const C0 = fill( tc.ldc * tc.N, st );
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B, tc.name + ': generated B' );
		assertReference( C0, tc.C0, tc.name + ': generated C0' );
	}
	const sa = store( A, tc.lda, ra, ca, layout );
	const sb = store( B, tc.ldb, rb, cb, layout );
	const sc = store( C0, tc.ldc, tc.M, tc.N, layout );
	dgemm( TRANS[ tc.transa ], TRANS[ tc.transb ], tc.M, tc.N, tc.K, fromHex( tc.alpha[ 0 ] ), sa.buf, sa.s1, sa.s2, sa.off, sb.buf, sb.s1, sb.s2, sb.off, fromHex( tc.beta[ 0 ] ), sc.buf, sc.s1, sc.s2, sc.off ); // eslint-disable-line max-len
	const out = [];
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = sc.off + ( i * sc.s1 ) + ( j * sc.s2 );
			out.push( sc.buf[ p ] );
			sc.buf[ p ] = NaN;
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

test( 'dgemm: transa = no-transpose matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_nn_133x6x300, reforder_nn_5x6x600, reforder_nn_6x7x5_beta1, reforder_nn_7x5x6, reforder_nn_9x9x9_beta0, reforder_nt_6x5x513_beta0, reforder_nt_20x9x260_beta1, reforder_nt_6x70x9, reforder_nt_7x6x9 ] ); // eslint-disable-line max-len
});

test( 'dgemm: transa = transpose matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_tn_133x5x300, reforder_tn_5x6x256_beta0, reforder_tn_5x6x600, reforder_tn_6x6x5_beta0, reforder_tn_7x5x6, reforder_tt_5x70x300_beta0, reforder_tt_5x9x7_beta1, reforder_tt_6x5x512, reforder_tt_6x5x513_beta1, reforder_tt_9x7x8 ] ); // eslint-disable-line max-len
});
