/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarfx from './../lib/strided.js';
import { assertReference, toHex } from '../../../../test/harness/exact.js';
import zlarfx_signed_zeros_left from './fixtures/zlarfx_signed_zeros_left.json' with { type: 'json' };
import zlarfx_signed_zeros_right from './fixtures/zlarfx_signed_zeros_right.json' with { type: 'json' };
import zlarfx_sum_neg_zero_left from './fixtures/zlarfx_sum_neg_zero_left.json' with { type: 'json' };
import zlarfx_sum_neg_zero_right from './fixtures/zlarfx_sum_neg_zero_right.json' with { type: 'json' };
import zlarfx_sum_neg_zero_right_n10 from './fixtures/zlarfx_sum_neg_zero_right_n10.json' with { type: 'json' };
import zlarfx_order1_general_v_left from './fixtures/zlarfx_order1_general_v_left.json' with { type: 'json' };
import zlarfx_order1_general_v_right from './fixtures/zlarfx_order1_general_v_right.json' with { type: 'json' };

// FIXTURES //

import left_m_1_n_3 from './fixtures/left_m_1_n_3.json' with { type: 'json' };
import left_m_2_n_3 from './fixtures/left_m_2_n_3.json' with { type: 'json' };
import left_m_3_n_2 from './fixtures/left_m_3_n_2.json' with { type: 'json' };
import left_m_4_n_2 from './fixtures/left_m_4_n_2.json' with { type: 'json' };
import left_m_5_n_2 from './fixtures/left_m_5_n_2.json' with { type: 'json' };
import left_m_6_n_2 from './fixtures/left_m_6_n_2.json' with { type: 'json' };
import left_m_7_n_2 from './fixtures/left_m_7_n_2.json' with { type: 'json' };
import left_m_8_n_2 from './fixtures/left_m_8_n_2.json' with { type: 'json' };
import left_m_9_n_2 from './fixtures/left_m_9_n_2.json' with { type: 'json' };
import left_m_10_n_2 from './fixtures/left_m_10_n_2.json' with { type: 'json' };
import right_m_3_n_1 from './fixtures/right_m_3_n_1.json' with { type: 'json' };
import right_m_3_n_2 from './fixtures/right_m_3_n_2.json' with { type: 'json' };
import right_m_2_n_3 from './fixtures/right_m_2_n_3.json' with { type: 'json' };
import right_m_2_n_4 from './fixtures/right_m_2_n_4.json' with { type: 'json' };
import right_m_2_n_5 from './fixtures/right_m_2_n_5.json' with { type: 'json' };
import right_m_2_n_6 from './fixtures/right_m_2_n_6.json' with { type: 'json' };
import right_m_2_n_7 from './fixtures/right_m_2_n_7.json' with { type: 'json' };
import right_m_2_n_8 from './fixtures/right_m_2_n_8.json' with { type: 'json' };
import right_m_2_n_9 from './fixtures/right_m_2_n_9.json' with { type: 'json' };
import right_m_2_n_10 from './fixtures/right_m_2_n_10.json' with { type: 'json' };
import tau_0 from './fixtures/tau_0.json' with { type: 'json' };
import left_m_12_n_3_general from './fixtures/left_m_12_n_3_general.json' with { type: 'json' };
import right_m_3_n_12_general from './fixtures/right_m_3_n_12_general.json' with { type: 'json' };

// FUNCTIONS //

/**
* Builds a column-major M-by-N complex matrix from flat interleaved re/im column-major data.
*
* @private
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - cols
* @param {Array} values - interleaved re/im values in column-major order
* @returns {Complex128Array} complex matrix
*/
function buildMatrix( M, N, values ) {
	return new Complex128Array( values );
}

/**
* Gets the Float64 view of a result matrix for comparison.
*
* @private
* @param {Complex128Array} C - complex matrix
* @returns {Array} array of Float64 values
*/
function getView( C ) {
	return toArray( reinterpret( C, 0 ) );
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

test( 'zlarfx is a function', function t() {
	assert.equal( typeof zlarfx, 'function' );
} );

test( 'zlarfx: left M=1 N=3', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.5, 0.3 );
	const tc = left_m_1_n_3;
	const v = new Complex128Array( [ 1.0, 0.0 ] );
	const C = buildMatrix( 1, 3, [
		2.0, 1.0, 3.0, -1.0, 4.0, 0.5
	]);
	zlarfx( 'left', 1, 3, v, 1, 0, tau, C, 1, 1, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=2 N=3', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.6, -0.2 );
	const tc = left_m_2_n_3;
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.3 ] );
	const C = buildMatrix( 2, 3, [
		1.0,
		2.0,
		4.0,
		-1.0,
		2.0,
		0.5,
		5.0,
		3.0,
		3.0,
		-1.0,
		6.0,
		0.0
	]);
	zlarfx( 'left', 2, 3, v, 1, 0, tau, C, 1, 2, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=3 N=2', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.2, 0.4 );
	const tc = left_m_3_n_2;
	const v = new Complex128Array( [ 1.0, 0.0, 0.3, -0.5, -0.4, 0.2 ] );
	const C = buildMatrix( 3, 2, [
		2.0,
		1.0,
		3.0,
		-2.0,
		5.0,
		0.0,
		1.0,
		-0.5,
		4.0,
		1.0,
		6.0,
		-3.0
	]);
	zlarfx( 'left', 3, 2, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=4 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.4, -0.1 );
	const v = new Complex128Array([
		1.0, 0.0, 0.3, 0.1, -0.4, 0.2, 0.2, -0.3
	]);
	const vals = [];
	const M = 4;
	const N = 2;
	const tc = left_m_4_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.1 * (i - j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=5 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.5, 0.2 );
	const v = new Complex128Array([
		1.0, 0.0, 0.2, -0.3, -0.3, 0.1, 0.4, 0.2, -0.1, -0.4
	]);
	const vals = [];
	const M = 5;
	const N = 2;
	const tc = left_m_5_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.1 * i );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=6 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.3, -0.3 );
	const v = new Complex128Array([
		1.0, 0.0, 0.2, -0.1, -0.3, 0.3, 0.4, -0.2, -0.1, 0.4, 0.5, 0.1
	]);
	const vals = [];
	const M = 6;
	const N = 2;
	const tc = left_m_6_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.2 * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=7 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.1, 0.5 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.2,
		0.1,
		-0.3,
		-0.2,
		0.4,
		0.3,
		-0.1,
		-0.1,
		0.5,
		0.2,
		-0.2,
		0.4
	]);
	const vals = [];
	const M = 7;
	const N = 2;
	const tc = left_m_7_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( -0.1 * i );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=8 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.6, -0.4 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.1,
		-0.2,
		-0.2,
		0.1,
		0.3,
		0.3,
		-0.4,
		-0.1,
		0.15,
		0.25,
		-0.25,
		-0.15,
		0.35,
		0.05
	]);
	const vals = [];
	const M = 8;
	const N = 2;
	const tc = left_m_8_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.3 * (i - j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=9 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.7, 0.1 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.1,
		0.2,
		-0.2,
		-0.1,
		0.3,
		0.1,
		-0.4,
		0.2,
		0.15,
		-0.3,
		-0.25,
		0.15,
		0.35,
		-0.05,
		-0.05,
		0.35
	]);
	const vals = [];
	const M = 9;
	const N = 2;
	const tc = left_m_9_n_2;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( -0.2 * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=10 N=2', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.8, -0.2 );
	const vvals = [];
	const vals = [];
	const M = 10;
	const N = 2;
	const tc = left_m_10_n_2;
	for ( i = 1; i <= 10; i += 1 ) {
		vvals.push( 0.1 * i );
		vvals.push( -0.05 * i );
	}
	vvals[ 0 ] = 1.0;
	vvals[ 1 ] = 0.0;
	const v = new Complex128Array( vvals );
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + (0.5 * j) );
			vals.push( 0.1 * i * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=3 N=1', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.5, 0.3 );
	const tc = right_m_3_n_1;
	const v = new Complex128Array( [ 1.0, 0.0 ] );
	const C = buildMatrix( 3, 1, [
		2.0, 1.0, 3.0, -1.0, 4.0, 0.5
	]);
	zlarfx( 'right', 3, 1, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=3 N=2', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.6, 0.2 );
	const tc = right_m_3_n_2;
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, -0.3 ] );
	const C = buildMatrix( 3, 2, [
		1.0,
		0.5,
		3.0,
		1.0,
		5.0,
		-2.0,
		2.0,
		-1.0,
		4.0,
		0.0,
		6.0,
		3.0
	]);
	zlarfx( 'right', 3, 2, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=3', function t() {
	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.2, -0.4 );
	const tc = right_m_2_n_3;
	const v = new Complex128Array( [ 1.0, 0.0, 0.3, 0.5, -0.4, -0.2 ] );
	const C = buildMatrix( 2, 3, [
		2.0,
		1.0,
		4.0,
		-2.0,
		1.0,
		0.5,
		5.0,
		1.0,
		3.0,
		-0.5,
		6.0,
		3.0
	]);
	zlarfx( 'right', 2, 3, v, 1, 0, tau, C, 1, 2, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=4', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.4, 0.1 );
	const v = new Complex128Array([
		1.0, 0.0, 0.3, 0.1, -0.4, 0.2, 0.2, -0.3
	]);
	const vals = [];
	const M = 2;
	const N = 4;
	const tc = right_m_2_n_4;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.1 * (i + j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=5', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.5, -0.2 );
	const v = new Complex128Array([
		1.0, 0.0, 0.2, -0.3, -0.3, 0.1, 0.4, 0.2, -0.1, -0.4
	]);
	const vals = [];
	const M = 2;
	const N = 5;
	const tc = right_m_2_n_5;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.15 * i * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=6', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.3, 0.3 );
	const v = new Complex128Array([
		1.0, 0.0, 0.2, -0.1, -0.3, 0.3, 0.4, -0.2, -0.1, 0.4, 0.5, 0.1
	]);
	const vals = [];
	const M = 2;
	const N = 6;
	const tc = right_m_2_n_6;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( -0.1 * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=7', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.1, -0.5 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.2,
		0.1,
		-0.3,
		-0.2,
		0.4,
		0.3,
		-0.1,
		-0.1,
		0.5,
		0.2,
		-0.2,
		0.4
	]);
	const vals = [];
	const M = 2;
	const N = 7;
	const tc = right_m_2_n_7;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.2 * i );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=8', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.6, 0.4 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.1,
		-0.2,
		-0.2,
		0.1,
		0.3,
		0.3,
		-0.4,
		-0.1,
		0.15,
		0.25,
		-0.25,
		-0.15,
		0.35,
		0.05
	]);
	const vals = [];
	const M = 2;
	const N = 8;
	const tc = right_m_2_n_8;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( -0.15 * (i + j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=9', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.7, -0.1 );
	const v = new Complex128Array([
		1.0,
		0.0,
		0.1,
		0.2,
		-0.2,
		-0.1,
		0.3,
		0.1,
		-0.4,
		0.2,
		0.15,
		-0.3,
		-0.25,
		0.15,
		0.35,
		-0.05,
		-0.05,
		0.35
	]);
	const vals = [];
	const M = 2;
	const N = 9;
	const tc = right_m_2_n_9;
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.1 * (i + j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=2 N=10', function t() {
	let i, j;

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 1.8, 0.2 );
	const vvals = [];
	const vals = [];
	const M = 2;
	const N = 10;
	const tc = right_m_2_n_10;
	for ( i = 1; i <= 10; i += 1 ) {
		vvals.push( 0.1 * i );
		vvals.push( 0.05 * i );
	}
	vvals[ 0 ] = 1.0;
	vvals[ 1 ] = 0.0;
	const v = new Complex128Array( vvals );
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + (0.5 * j) );
			vals.push( -0.1 * i * j );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: tau=0 does nothing', function t() {

	const WORK = new Complex128Array( 10 );
	const tau = new Complex128( 0.0, 0.0 );
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.3, -0.2, 0.1 ] );
	const C = buildMatrix( 3, 2, [
		1.0,
		2.0,
		4.0,
		0.5,
		6.0,
		-3.0,
		3.0,
		-1.0,
		5.0,
		2.0,
		7.0,
		1.0
	]);
	const tc = tau_0;
	zlarfx( 'left', 3, 2, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: left M=12 N=3 general (calls zlarf)', function t() {
	let i, j;

	const WORK = new Complex128Array( 20 );
	const tau = new Complex128( 1.4, -0.3 );
	const vvals = [];
	const vals = [];
	const M = 12;
	const N = 3;
	const tc = left_m_12_n_3_general;
	for ( i = 1; i <= M; i += 1 ) {
		vvals.push( 0.1 * i );
		vvals.push( -0.05 * i );
	}
	vvals[ 0 ] = 1.0;
	vvals[ 1 ] = 0.0;
	const v = new Complex128Array( vvals );
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( 0.2 * (i - j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'left', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: right M=3 N=12 general (calls zlarf)', function t() {
	let i, j;

	const WORK = new Complex128Array( 20 );
	const tau = new Complex128( 1.4, 0.3 );
	const vvals = [];
	const vals = [];
	const M = 3;
	const N = 12;
	const tc = right_m_3_n_12_general;
	for ( i = 1; i <= N; i += 1 ) {
		vvals.push( 0.1 * i );
		vvals.push( 0.05 * i );
	}
	vvals[ 0 ] = 1.0;
	vvals[ 1 ] = 0.0;
	const v = new Complex128Array( vvals );
	for ( j = 1; j <= N; j += 1 ) {
		for ( i = 1; i <= M; i += 1 ) {
			vals.push( i + ((j-1) * M) );
			vals.push( -0.1 * (i + j) );
		}
	}
	const C = buildMatrix( M, N, vals );
	zlarfx( 'right', M, N, v, 1, 0, tau, C, 1, M, 0, WORK, 1, 0 );
	assert.deepStrictEqual( getView( C ), tc.C, 'C' );
} );

test( 'zlarfx: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// T1 = ONE - TAU*V(1)*DCONJG(V(1)): ONE is complex, so T1 = ( 0, +0 ) here, not ( 0, -0 )
	const WORK = new Complex128Array( 3 );
	let v = new Complex128Array( [ 1, 0 ] );
	let tau = new Complex128( 1, 0 );
	let C = new Complex128Array( [ -2, 1, 3, -1, -0, -0 ] );
	zlarfx( 'left', 1, 3, v, 1, 0, tau, C, 1, 1, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarfx_signed_zeros_left.C, 'left' );
	C = new Complex128Array( [ -2, 1, 3, -1, -0, -0 ] );
	zlarfx( 'right', 3, 1, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarfx_signed_zeros_right.C, 'right' );

	// Order 1 with a general V(1): T1 is ( TAU*V(1) )*DCONJG( V(1) ) in the reference's order, not TAU*|V(1)|^2
	v = new Complex128Array( [ 0.1, 0.1 ] );
	tau = new Complex128( 1.1, 0.1 );
	C = new Complex128Array( [ 0, 1, 3, -1, 4, 0.5 ] );
	zlarfx( 'left', 1, 3, v, 1, 0, tau, C, 1, 1, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarfx_order1_general_v_left.C, 'general left' );
	C = new Complex128Array( [ 0, 1, 3, -1, 4, 0.5 ] );
	zlarfx( 'right', 3, 1, v, 1, 0, tau, C, 1, 3, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarfx_order1_general_v_right.C, 'general right' );
});

test( 'zlarfx: each unrolled sum starts from its first product, so an all -0 sum stays -0 (ticket 0163)', function t() {
	// SUM = V1*C(1,J) + V2*C(2,J): both real parts are -0, so SUM's is -0 and C(1,J) = -0 - SUM*T1 is +0; starting from 0.0 gives +0 and leaves -0
	const WORK = new Complex128Array( 2 );
	const tau = new Complex128( 1, 0 );
	let v = new Complex128Array( [ 1, -0, 1, -0 ] );
	let C = new Complex128Array( [ -0, 0, -0, 0 ] );
	zlarfx( 'left', 2, 1, v, 1, 0, tau, C, 1, 2, 0, WORK, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ), toHex ), zlarfx_sum_neg_zero_left.C, 'left' );
	v = new Complex128Array( [ 1, 0, 1, 0 ] );
	C = new Complex128Array( [ -0, 0, -0, 0 ] );
	zlarfx( 'right', 1, 2, v, 1, 0, tau, C, 1, 1, 0, WORK, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ), toHex ), zlarfx_sum_neg_zero_right.C, 'right' );

	// Order 10 is still unrolled; the general zlarf path would give -0 here
	v = new Complex128Array( [ 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0 ] );
	C = new Complex128Array( [ -0, 0, -0, 0, -0, 0, -0, 0, -0, 0, -0, 0, -0, 0, -0, 0, -0, 0, -0, 0 ] );
	zlarfx( 'right', 1, 10, v, 1, 0, tau, C, 1, 1, 0, WORK, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ), toHex ), zlarfx_sum_neg_zero_right_n10.C, 'right, order 10' );
});

test( 'zlarfx: touches only the M-by-N block of C (unrolled and general orders)', function t() {
	// C sits in a buffer with a spare row and column filled with a sentinel, and v has a spare entry, so a loop that runs one step too far changes the sentinel
	const SENT = 777.0;
	const cases = [ [ 'left', 1, 2 ], [ 'left', 3, 2 ], [ 'left', 10, 2 ], [ 'left', 11, 2 ], [ 'right', 2, 1 ], [ 'right', 2, 3 ], [ 'right', 2, 10 ], [ 'right', 2, 11 ] ]; // eslint-disable-line max-len
	const tau = new Complex128( 1.25, -0.5 );
	let order, side, ldc, buf, M, N, C, v, i, j, k;
	for ( k = 0; k < cases.length; k += 1 ) {
		side = cases[ k ][ 0 ];
		M = cases[ k ][ 1 ];
		N = cases[ k ][ 2 ];
		order = ( side === 'left' ) ? M : N;
		ldc = M + 1;
		buf = [];
		for ( j = 0; j <= N; j += 1 ) {
			for ( i = 0; i < ldc; i += 1 ) {
				if ( i < M && j < N ) {
					buf.push( 0.5 + i - ( 0.25 * j ), ( 0.1 * i ) - j );
				} else {
					buf.push( SENT, SENT );
				}
			}
		}
		C = new Complex128Array( buf );
		buf = [];
		for ( i = 0; i < order; i += 1 ) {
			buf.push( ( i === 0 ) ? 1.0 : 0.3 * i, -0.2 * i );
		}
		buf.push( 1.0e300, 1.0e300 );
		v = new Complex128Array( buf );
		zlarfx( side, M, N, v, 1, 0, tau, C, 1, ldc, 0, new Complex128Array( order + 2 ), 1, 0 ); // eslint-disable-line max-len
		buf = reinterpret( C, 0 );
		for ( j = 0; j <= N; j += 1 ) {
			for ( i = 0; i < ldc; i += 1 ) {
				if ( i >= M || j >= N ) {
					assert.equal( buf[ 2 * ( i + ( j * ldc ) ) ], SENT, side + ' ' + M + 'x' + N + ': C[' + i + ',' + j + '] re' ); // eslint-disable-line max-len
					assert.equal( buf[ ( 2 * ( i + ( j * ldc ) ) ) + 1 ], SENT, side + ' ' + M + 'x' + N + ': C[' + i + ',' + j + '] im' ); // eslint-disable-line max-len
				}
			}
		}
	}
});
