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
import Complex128Array from '/Users/rreusser/gh/rreusser/blahpack/node_modules/@stdlib/array/complex128/lib/index.js';
import Complex128 from '/Users/rreusser/gh/rreusser/blahpack/node_modules/@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '/Users/rreusser/gh/rreusser/blahpack/lib/util.js';
import zgemv from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/lib/index.js';
import base from '/Users/rreusser/gh/rreusser/blahpack/bench/audit-0133/zgemv/conv/base-old.js';
import { assertReference, fromHex } from '/Users/rreusser/gh/rreusser/blahpack/test/harness/exact.js';

// FIXTURES //

import zgemv_basic from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_basic.json' with { type: 'json' };
import zgemv_conj_trans from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_conj_trans.json' with { type: 'json' };
import zgemv_alpha_beta from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_alpha_beta.json' with { type: 'json' };
import zgemv_zero_dim from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_zero_dim.json' with { type: 'json' };
import zgemv_trans from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_trans.json' with { type: 'json' };
import zgemv_stride from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/zgemv_stride.json' with { type: 'json' };
import reforder_n_7x7 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_7x7.json' with { type: 'json' };
import reforder_n_17x10 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_17x10.json' with { type: 'json' };
import reforder_n_9x13_neg from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_9x13_neg.json' with { type: 'json' };
import reforder_n_5x1 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_5x1.json' with { type: 'json' };
import reforder_n_1x6 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_1x6.json' with { type: 'json' };
import reforder_n_5x2051 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_n_5x2051.json' with { type: 'json' };
import reforder_t_7x9 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_7x9.json' with { type: 'json' };
import reforder_t_10x17 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_10x17.json' with { type: 'json' };
import reforder_t_13x6_neg from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_13x6_neg.json' with { type: 'json' };
import reforder_t_8x5 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_8x5.json' with { type: 'json' };
import reforder_t_9x1 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_9x1.json' with { type: 'json' };
import reforder_t_70x67 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_70x67.json' with { type: 'json' };
import reforder_t_5x2051 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_5x2051.json' with { type: 'json' };
import reforder_t_overflow from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_t_overflow.json' with { type: 'json' };
import reforder_c_7x9 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_7x9.json' with { type: 'json' };
import reforder_c_10x17 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_10x17.json' with { type: 'json' };
import reforder_c_13x6_neg from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_13x6_neg.json' with { type: 'json' };
import reforder_c_9x1 from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_9x1.json' with { type: 'json' };
import reforder_c_67x70_neg from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_67x70_neg.json' with { type: 'json' };
import reforder_c_6x2050_neg from '/Users/rreusser/gh/rreusser/blahpack/lib/blas/zgemv/test/fixtures/reforder_c_6x2050_neg.json' with { type: 'json' };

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

test( 'zgemv: main export is a function', function t() {
	assert.strictEqual( typeof zgemv, 'function' );
});

test( 'zgemv: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof zgemv.strided, 'function' );
});

test( 'zgemv: basic trans=N (M=2, N=2, alpha=(1,0), beta=(0,0))', function t() {

	const tc = zgemv_basic;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_basic y' );
});

test( 'zgemv: conjugate transpose (trans=C, M=2, N=2)', function t() {

	const tc = zgemv_conj_trans;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const x = new Complex128Array( [ 1, 1, 1, 1 ] );
	const y = new Complex128Array( 2 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'conjugate-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_conj_trans y' );
});

test( 'zgemv: alpha and beta scaling (trans=N)', function t() {

	const tc = zgemv_alpha_beta;
	const A = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 0, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1 ] );
	const alpha = new Complex128( 2, 1 );
	const beta = new Complex128( 1, 1 );
	const result = base( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_alpha_beta y' );
});

test( 'zgemv: zero dimensions (M=0, N=0) — quick return', function t() {

	const tc = zgemv_zero_dim;
	const A = new Complex128Array( 0 );
	const x = new Complex128Array( 0 );
	const y = new Complex128Array( [ 99, 88 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 0, 0, alpha, A, 1, 1, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_zero_dim y' );
});

test( 'zgemv: transpose (trans=T, no conjugate)', function t() {

	const tc = zgemv_trans;
	const A = new Complex128Array( [ 1, 1, 2, 2, 3, 3, 4, 4 ] );
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const y = new Complex128Array( 2 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_trans y' );
});

test( 'zgemv: alpha=0, beta=1 quick return (y unchanged)', function t() {

	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 1, 2, 2 ] );
	const y = new Complex128Array( [ 5, 6, 7, 8 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 1, 0 );
	const result = base( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assert.deepStrictEqual( toArray( reinterpret( y, 0 ) ), [ 5, 6, 7, 8 ] );
});

test( 'zgemv: alpha=0, non-trivial beta (y := beta*y only)', function t() {

	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 1, 2, 2 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 2, 0 );
	const result = base( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assert.deepStrictEqual( toArray( reinterpret( y, 0 ) ), [ 2, 0, 0, 2 ] );
});

test( 'zgemv: non-unit stride (incx=2, incy=2, trans=N)', function t() {

	const tc = zgemv_stride;
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 1, 99, 99, 2, 2 ] );
	const y = new Complex128Array( [ 0, 0, 88, 88, 0, 0 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = base( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 2, 0, beta, y, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 'zgemv_stride y' );
});

// strided validation tests

test( 'zgemv: strided throws TypeError for invalid trans', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	assert.throws( function throws() {
		zgemv.strided( 'invalid', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	}, TypeError );
});

test( 'zgemv: strided throws RangeError for negative M', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	assert.throws( function throws() {
		zgemv.strided( 'no-transpose', -1, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemv: strided throws RangeError for negative N', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	assert.throws( function throws() {
		zgemv.strided( 'no-transpose', 2, -1, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemv: strided throws RangeError for zero strideX', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	assert.throws( function throws() {
		zgemv.strided( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 0, 0, beta, y, 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zgemv: strided throws RangeError for zero strideY', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 0 ] );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( 2 );
	assert.throws( function throws() {
		zgemv.strided( 'no-transpose', 2, 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 0, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// Reference order (ticket 0133): every layout of the same logical matrix gives gfortran's bits.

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
* Returns a reference-order fixture's inputs (interleaved doubles): regenerated from its seed when it has one (and checked against the printed inputs when those are present), else the printed inputs.
*
* @private
* @param {Object} tc - fixture
* @returns {Object} `{ A, x, y0, lenx, leny }`
*/
function inputs( tc ) {
	let A, x, y0, st;
	const lenx = ( tc.trans === 'N' ) ? tc.N : tc.M;
	const leny = ( tc.trans === 'N' ) ? tc.M : tc.N;
	const nx = 2 * ( 1 + ( ( lenx - 1 ) * Math.abs( tc.incx ) ) );
	const ny = 2 * ( 1 + ( ( leny - 1 ) * Math.abs( tc.incy ) ) );
	if ( tc.seed === void 0 ) {
		A = new Float64Array( tc.A.map( fromHex ) );
		x = new Float64Array( tc.x.map( fromHex ) );
		y0 = new Float64Array( tc.y0.map( fromHex ) );
	} else {
		st = {
			'seed': tc.seed
		};
		A = fill( 2 * tc.lda * tc.N, st );
		x = fill( nx, st );
		y0 = fill( ny, st );
		if ( tc.A ) {
			assertReference( A, tc.A, tc.name + ': generated A' );
			assertReference( x, tc.x, tc.name + ': generated x' );
			assertReference( y0, tc.y0, tc.name + ': generated y0' );
		}
	}
	return {
		'A': A,
		'x': x,
		'y0': y0,
		'lenx': lenx,
		'leny': leny
	};
}

/**
* Runs a reference-order fixture with A stored in a given layout (unused slots NaN). `x` and `y` sit inside padding filled with a sentinel, and the padding of `y` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Float64Array} output `y` storage (interleaved doubles)
*/
function runReference( tc, layout ) {
	let off, sa1, sa2, A, i, j, p, q;
	const PAD = 8;
	const SENTINEL = 7.0;
	const inp = inputs( tc );
	const x = new Float64Array( inp.x.length + ( 2 * PAD ) ).fill( SENTINEL );
	const y = new Float64Array( inp.y0.length + ( 2 * PAD ) ).fill( SENTINEL );
	x.set( inp.x, PAD );
	y.set( inp.y0, PAD );
	if ( layout === 'col' ) {
		sa1 = 1;
		sa2 = tc.lda;
		off = 0;
	} else if ( layout === 'row' ) {
		sa1 = tc.N;
		sa2 = 1;
		off = 0;
	} else if ( layout === 'reversed' ) {
		sa1 = -tc.N;
		sa2 = 1;
		off = ( tc.M - 1 ) * tc.N;
	} else {
		sa1 = 2;
		sa2 = ( 2 * tc.M ) + 3;
		off = 1;
	}
	A = new Float64Array( 2 * ( off + 1 + ( Math.abs( sa1 ) * tc.M ) + ( Math.abs( sa2 ) * tc.N ) ) ).fill( NaN );
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = 2 * ( off + ( i * sa1 ) + ( j * sa2 ) );
			q = 2 * ( i + ( j * tc.lda ) );
			A[ p ] = inp.A[ q ];
			A[ p + 1 ] = inp.A[ q + 1 ];
		}
	}
	base( TRANS[ tc.trans ], tc.M, tc.N, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( A.buffer ), sa1, sa2, off, new Complex128Array( x.buffer ), tc.incx, ( PAD / 2 ) + ( ( tc.incx < 0 ) ? ( inp.lenx - 1 ) * -tc.incx : 0 ), new Complex128( fromHex( tc.beta[ 0 ] ), fromHex( tc.beta[ 1 ] ) ), new Complex128Array( y.buffer ), tc.incy, ( PAD / 2 ) + ( ( tc.incy < 0 ) ? ( inp.leny - 1 ) * -tc.incy : 0 ) ); // eslint-disable-line max-len
	for ( i = 0; i < PAD; i++ ) {
		assert.strictEqual( y[ i ], SENTINEL, tc.name + ' ' + layout + ': y padding before' );
		assert.strictEqual( y[ y.length - 1 - i ], SENTINEL, tc.name + ' ' + layout + ': y padding after' );
	}
	return y.subarray( PAD, y.length - PAD );
}

/**
* Asserts that a reference-order fixture gives gfortran's bits in every layout.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	let tc, k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		assertReference( runReference( tc, 'col' ), tc.y, tc.name + ' column-major' );
		assertReference( runReference( tc, 'row' ), tc.y, tc.name + ' row-major' );
		assertReference( runReference( tc, 'reversed' ), tc.y, tc.name + ' row-major, rows reversed' );
		assertReference( runReference( tc, 'general' ), tc.y, tc.name + ' general strides' );
	}
}

test( 'zgemv: no-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_n_7x7, reforder_n_17x10, reforder_n_9x13_neg, reforder_n_5x1, reforder_n_1x6, reforder_n_5x2051 ] ); // eslint-disable-line max-len
});

test( 'zgemv: transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_t_7x9, reforder_t_10x17, reforder_t_13x6_neg, reforder_t_8x5, reforder_t_9x1, reforder_t_70x67, reforder_t_5x2051, reforder_t_overflow ] ); // eslint-disable-line max-len
});

test( 'zgemv: conjugate transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_c_7x9, reforder_c_10x17, reforder_c_13x6_neg, reforder_c_9x1, reforder_c_67x70_neg, reforder_c_6x2050_neg ] ); // eslint-disable-line max-len
});
