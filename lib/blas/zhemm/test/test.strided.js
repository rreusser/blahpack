/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import zhemm from './../lib/strided.js';

// FIXTURES //

import left_upper_basic from './fixtures/left_upper_basic.json' with { type: 'json' };
import left_lower_basic from './fixtures/left_lower_basic.json' with { type: 'json' };
import right_upper_basic from './fixtures/right_upper_basic.json' with { type: 'json' };
import right_lower_basic from './fixtures/right_lower_basic.json' with { type: 'json' };
import complex_alpha_beta from './fixtures/complex_alpha_beta.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import left_lower_nonzero_beta from './fixtures/left_lower_nonzero_beta.json' with { type: 'json' };
import right_upper_nonzero_beta from './fixtures/right_upper_nonzero_beta.json' with { type: 'json' };
import reforder_ll_257x6_beta0 from './fixtures/reforder_ll_257x6_beta0.json' with { type: 'json' };
import reforder_ll_2x1 from './fixtures/reforder_ll_2x1.json' with { type: 'json' };
import reforder_ll_300x5 from './fixtures/reforder_ll_300x5.json' with { type: 'json' };
import reforder_ll_520x4 from './fixtures/reforder_ll_520x4.json' with { type: 'json' };
import reforder_ll_5x3_beta1 from './fixtures/reforder_ll_5x3_beta1.json' with { type: 'json' };
import reforder_ll_6x5 from './fixtures/reforder_ll_6x5.json' with { type: 'json' };
import reforder_ll_7x6_beta0 from './fixtures/reforder_ll_7x6_beta0.json' with { type: 'json' };
import reforder_ll_9x70_beta0 from './fixtures/reforder_ll_9x70_beta0.json' with { type: 'json' };
import reforder_lu_1x3 from './fixtures/reforder_lu_1x3.json' with { type: 'json' };
import reforder_lu_261x5_beta0 from './fixtures/reforder_lu_261x5_beta0.json' with { type: 'json' };
import reforder_lu_300x6 from './fixtures/reforder_lu_300x6.json' with { type: 'json' };
import reforder_lu_3x5_beta0 from './fixtures/reforder_lu_3x5_beta0.json' with { type: 'json' };
import reforder_lu_520x4_beta1 from './fixtures/reforder_lu_520x4_beta1.json' with { type: 'json' };
import reforder_lu_6x70 from './fixtures/reforder_lu_6x70.json' with { type: 'json' };
import reforder_lu_7x6 from './fixtures/reforder_lu_7x6.json' with { type: 'json' };
import reforder_lu_9x9_beta1 from './fixtures/reforder_lu_9x9_beta1.json' with { type: 'json' };
import reforder_rl_1x2 from './fixtures/reforder_rl_1x2.json' with { type: 'json' };
import reforder_rl_3x5_beta1 from './fixtures/reforder_rl_3x5_beta1.json' with { type: 'json' };
import reforder_rl_4x520 from './fixtures/reforder_rl_4x520.json' with { type: 'json' };
import reforder_rl_5x300 from './fixtures/reforder_rl_5x300.json' with { type: 'json' };
import reforder_rl_5x6 from './fixtures/reforder_rl_5x6.json' with { type: 'json' };
import reforder_rl_6x257_beta0 from './fixtures/reforder_rl_6x257_beta0.json' with { type: 'json' };
import reforder_rl_6x7_beta0 from './fixtures/reforder_rl_6x7_beta0.json' with { type: 'json' };
import reforder_rl_70x9_beta0 from './fixtures/reforder_rl_70x9_beta0.json' with { type: 'json' };
import reforder_ru_3x1 from './fixtures/reforder_ru_3x1.json' with { type: 'json' };
import reforder_ru_4x520_beta1 from './fixtures/reforder_ru_4x520_beta1.json' with { type: 'json' };
import reforder_ru_5x257_beta0 from './fixtures/reforder_ru_5x257_beta0.json' with { type: 'json' };
import reforder_ru_5x3_beta0 from './fixtures/reforder_ru_5x3_beta0.json' with { type: 'json' };
import reforder_ru_6x300 from './fixtures/reforder_ru_6x300.json' with { type: 'json' };
import reforder_ru_6x7 from './fixtures/reforder_ru_6x7.json' with { type: 'json' };
import reforder_ru_70x6 from './fixtures/reforder_ru_70x6.json' with { type: 'json' };
import reforder_ru_9x9_beta1 from './fixtures/reforder_ru_9x9_beta1.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that an array equals the expected values (by value: +0 equals -0).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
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

// TESTS //

test( 'zhemm: left_upper_basic', function t() {
	const tc = left_upper_basic;

	// A is 3x3 Hermitian upper, LDA=3

	// A = [2 1+i 3-2i; * 4 2+i; * * 5]
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,       // col 1: A(1,1)=2, A(2,1)=0, A(3,1)=0
		1,
		1,
		4,
		0,
		0,
		0,       // col 2: A(1,2)=1+i, A(2,2)=4, A(3,2)=0
		3,
		-2,
		2,
		1,
		5,
		0       // col 3: A(1,3)=3-2i, A(2,3)=2+i, A(3,3)=5
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,    // col 1
		4,
		2,
		5,
		0,
		6,
		-0.5     // col 2
	]);
	const C = new Complex128Array( 6 );

	zhemm( 'left', 'upper', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: left_lower_basic', function t() {
	const tc = left_lower_basic;

	// A is 3x3 Hermitian lower
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		3,
		2,      // col 1: A(1,1)=2, A(2,1)=1-i, A(3,1)=3+2i
		0,
		0,
		4,
		0,
		2,
		-1,      // col 2: A(1,2)=0, A(2,2)=4, A(3,2)=2-i
		0,
		0,
		0,
		0,
		5,
		0        // col 3: A(1,3)=0, A(2,3)=0, A(3,3)=5
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zhemm( 'left', 'lower', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: right_upper_basic', function t() {
	const tc = right_upper_basic;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		0,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		0
	]);

	// B is 2x3, LDB=2
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zhemm( 'right', 'upper', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: right_lower_basic', function t() {
	const tc = right_lower_basic;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		3,
		2,
		0,
		0,
		4,
		0,
		2,
		-1,
		0,
		0,
		0,
		0,
		5,
		0
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zhemm( 'right', 'lower', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: complex_alpha_beta', function t() {
	const tc = complex_alpha_beta;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		0,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		0
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zhemm( 'left', 'upper', 3, 2, new Complex128( 2, 1 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0.5, -0.5 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Complex128Array( 9 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array([
		1,
		2,
		3,
		4,
		5,
		6,
		7,
		8
	]);

	zhemm( 'left', 'upper', 2, 2, new Complex128( 0, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 2, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: m_zero', function t() {

	const tc = m_zero;
	const C = new Complex128Array( [ 99, 0 ] );
	zhemm( 'left', 'upper', 0, 2, new Complex128( 1, 0 ), new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	const v = reinterpret( C, 0 );
	assert.ok( v[ 0 ] === tc.C[ 0 ], 'C[0]' );
	assert.ok( v[ 1 ] === tc.C[ 1 ], 'C[1]' );
});

test( 'zhemm: n_zero', function t() {

	const tc = n_zero;
	const C = new Complex128Array( [ 99, 0 ] );
	zhemm( 'left', 'upper', 2, 0, new Complex128( 1, 0 ), new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const v = reinterpret( C, 0 );
	assert.ok( v[ 0 ] === tc.C[ 0 ], 'C[0]' );
	assert.ok( v[ 1 ] === tc.C[ 1 ], 'C[1]' );
});

test( 'zhemm: scalar', function t() {
	const tc = scalar;
	const A = new Complex128Array( [ 3, 0 ] );
	const B = new Complex128Array( [ 5, 2 ] );
	const C = new Complex128Array( 1 );

	zhemm( 'left', 'upper', 1, 1, new Complex128( 2, 1 ), A, 1, 1, 0, B, 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: beta_zero', function t() {
	const tc = beta_zero;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		0,
		0,
		1,
		0
	]);
	const B = new Complex128Array([
		2,
		1,
		3,
		-1,
		4,
		0.5,
		5,
		2
	]);
	const C = new Complex128Array([
		999,
		999,
		999,
		999,
		999,
		999,
		999,
		999
	]);

	zhemm( 'left', 'lower', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: alpha_zero_beta_zero (zeros C)', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array([
		99,
		88,
		77,
		66,
		55,
		44,
		33,
		22
	]);

	zhemm( 'left', 'upper', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: left_lower_nonzero_beta', function t() {
	const tc = left_lower_nonzero_beta;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		3,
		2,
		0,
		0,
		4,
		0,
		2,
		-1,
		0,
		0,
		0,
		0,
		5,
		0
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zhemm( 'left', 'lower', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0.5, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: right_upper_nonzero_beta', function t() {
	const tc = right_upper_nonzero_beta;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		0,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		0
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zhemm( 'right', 'upper', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0.5, 0.5 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zhemm: writes only the M x N elements of C, not its padding', function t() {
	const shapes = [ [ 2, 3 ], [ 3, 2 ], [ 6, 7 ], [ 7, 6 ] ];
	const alphas = [ new Complex128( 0.0, 0.0 ), new Complex128( 0.7, -0.2 ) ];
	const betas = [ new Complex128( 0.5, 0.25 ), new Complex128( 0.0, 0.0 ) ];
	let side, msg, ka, M, N, A, B, C, v, i, j, q, s, u, w, z;
	for ( s = 0; s < 2; s++ ) {
		side = ( s === 0 ) ? 'left' : 'right';
		for ( u = 0; u < 2; u++ ) {
			for ( q = 0; q < shapes.length; q++ ) {
				M = shapes[ q ][ 0 ];
				N = shapes[ q ][ 1 ];
				ka = ( s === 0 ) ? M : N;

				// Every matrix has a padding row and column (finite values, so a stray write shows):
				A = new Complex128Array( ( ka + 1 ) * ( ka + 1 ) );
				v = reinterpret( A, 0 );
				for ( i = 0; i < v.length; i++ ) {
					v[ i ] = Math.sin( i + 1.0 );
				}
				B = new Complex128Array( ( M + 1 ) * ( N + 1 ) );
				v = reinterpret( B, 0 );
				for ( i = 0; i < v.length; i++ ) {
					v[ i ] = Math.cos( i + 0.5 );
				}
				for ( w = 0; w < alphas.length; w++ ) {
					for ( z = 0; z < betas.length; z++ ) {
						msg = side + '/' + u + ' ' + M + 'x' + N + ' alpha=' + w + ' beta=' + z; // eslint-disable-line max-len
						C = new Complex128Array( ( M + 1 ) * ( N + 1 ) );
						v = reinterpret( C, 0 );
						v.fill( 7.0 );
						zhemm( side, ( u === 0 ) ? 'upper' : 'lower', M, N, alphas[ w ], A, 1, ka + 1, 0, B, 1, M + 1, 0, betas[ z ], C, 1, M + 1, 0 ); // eslint-disable-line max-len
						for ( j = 0; j <= N; j++ ) {
							assert.equal( v[ 2 * ( M + ( j * ( M + 1 ) ) ) ], 7.0, msg + ': padding row' );
							assert.equal( v[ ( 2 * ( M + ( j * ( M + 1 ) ) ) ) + 1 ], 7.0, msg + ': padding row' ); // eslint-disable-line max-len
						}
						for ( i = 0; i <= M; i++ ) {
							assert.equal( v[ 2 * ( i + ( N * ( M + 1 ) ) ) ], 7.0, msg + ': padding column' );
							assert.equal( v[ ( 2 * ( i + ( N * ( M + 1 ) ) ) ) + 1 ], 7.0, msg + ': padding column' ); // eslint-disable-line max-len
						}
					}
				}
			}
		}
	}
});

// Reference order (ticket 0133): every layout of the same logical matrices gives gfortran's bits.

var SIDE = {
	'L': 'left',
	'R': 'right'
};
var UPLO = {
	'U': 'upper',
	'L': 'lower'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30), +0 and -0.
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
		switch ( Math.floor( s / 3 ) % 5 ) {
		case 0:
			out[ k ] = ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 );
			break;
		case 1:
			out[ k ] = 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) );
			break;
		case 2:
			out[ k ] = -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) );
			break;
		case 3:
			out[ k ] = u - 0.5;
			break;
		default:
			out[ k ] = ( s % 2 === 0 ) ? 0.0 : -0.0;
		}
	}
	return out;
}

/**
* Copies a column-major complex matrix (interleaved doubles, leading dimension `ld` in complex elements) into new NaN-poisoned storage of a given layout.
*
* @private
* @param {Float64Array} src - column-major source, interleaved
* @param {PositiveInteger} ld - leading dimension of `src` (complex elements)
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Object} `{ buf, s1, s2, off }`, strides and offset in complex elements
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
	const ka = ( tc.side === 'L' ) ? tc.M : tc.N;
	const A = fill( 2 * tc.lda * ka, st );
	const B = fill( 2 * tc.ldb * tc.N, st );
	const C0 = fill( 2 * tc.ldc * tc.N, st );
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B, tc.name + ': generated B' );
		assertReference( C0, tc.C0, tc.name + ': generated C0' );
	}

	// A is stored whole (both triangles and the diagonal's imaginary parts set); only the `uplo` triangle and the real diagonal may be read:
	const sa = store( A, tc.lda, ka, ka, layout );
	const sb = store( B, tc.ldb, tc.M, tc.N, layout );
	const sc = store( C0, tc.ldc, tc.M, tc.N, layout );
	const alpha = new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ); // eslint-disable-line max-len
	const beta = new Complex128( fromHex( tc.beta[ 0 ] ), fromHex( tc.beta[ 1 ] ) ); // eslint-disable-line max-len
	zhemm( SIDE[ tc.side ], UPLO[ tc.uplo ], tc.M, tc.N, alpha, new Complex128Array( sa.buf.buffer ), sa.s1, sa.s2, sa.off, new Complex128Array( sb.buf.buffer ), sb.s1, sb.s2, sb.off, beta, new Complex128Array( sc.buf.buffer ), sc.s1, sc.s2, sc.off ); // eslint-disable-line max-len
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

test( 'zhemm: side = left, uplo = upper matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_lu_1x3, reforder_lu_261x5_beta0, reforder_lu_300x6, reforder_lu_3x5_beta0, reforder_lu_520x4_beta1, reforder_lu_6x70, reforder_lu_7x6, reforder_lu_9x9_beta1 ] ); // eslint-disable-line max-len
});

test( 'zhemm: side = left, uplo = lower matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_ll_257x6_beta0, reforder_ll_2x1, reforder_ll_300x5, reforder_ll_520x4, reforder_ll_5x3_beta1, reforder_ll_6x5, reforder_ll_7x6_beta0, reforder_ll_9x70_beta0 ] ); // eslint-disable-line max-len
});

test( 'zhemm: side = right, uplo = upper matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_ru_3x1, reforder_ru_4x520_beta1, reforder_ru_5x257_beta0, reforder_ru_5x3_beta0, reforder_ru_6x300, reforder_ru_6x7, reforder_ru_70x6, reforder_ru_9x9_beta1 ] ); // eslint-disable-line max-len
});

test( 'zhemm: side = right, uplo = lower matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_rl_1x2, reforder_rl_3x5_beta1, reforder_rl_4x520, reforder_rl_5x300, reforder_rl_5x6, reforder_rl_6x257_beta0, reforder_rl_6x7_beta0, reforder_rl_70x9_beta0 ] ); // eslint-disable-line max-len
});
