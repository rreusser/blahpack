/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlatrs from './../lib/strided.js';

// FIXTURES //

import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_n_nonunit from './fixtures/upper_n_nonunit.json' with { type: 'json' };
import lower_n_nonunit from './fixtures/lower_n_nonunit.json' with { type: 'json' };
import upper_t_nonunit from './fixtures/upper_t_nonunit.json' with { type: 'json' };
import upper_c_nonunit from './fixtures/upper_c_nonunit.json' with { type: 'json' };
import lower_t_nonunit from './fixtures/lower_t_nonunit.json' with { type: 'json' };
import lower_c_nonunit from './fixtures/lower_c_nonunit.json' with { type: 'json' };
import upper_n_unit from './fixtures/upper_n_unit.json' with { type: 'json' };
import lower_n_unit from './fixtures/lower_n_unit.json' with { type: 'json' };
import upper_n_normin_y from './fixtures/upper_n_normin_y.json' with { type: 'json' };
import upper_c_unit from './fixtures/upper_c_unit.json' with { type: 'json' };
import lower_c_unit from './fixtures/lower_c_unit.json' with { type: 'json' };
import upper_n_4x4 from './fixtures/upper_n_4x4.json' with { type: 'json' };
import lower_t_unit_norminy from './fixtures/lower_t_unit_norminy.json' with { type: 'json' };
import upper_n_careful from './fixtures/upper_n_careful.json' with { type: 'json' };
import lower_n_careful from './fixtures/lower_n_careful.json' with { type: 'json' };
import upper_t_careful from './fixtures/upper_t_careful.json' with { type: 'json' };
import upper_c_careful from './fixtures/upper_c_careful.json' with { type: 'json' };
import lower_c_careful from './fixtures/lower_c_careful.json' with { type: 'json' };
import upper_n_unit_careful from './fixtures/upper_n_unit_careful.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };


// VARIABLES //

const BIG_SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM

function assertClose( actual, expected, tol, msg ) {
	const diff = Math.abs( actual - expected );
	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = diff / denom;
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// HELPERS //

/**
* Creates an NxN Complex128Array in column-major layout from a flat Float64 interleaved array.
*
* @private
* @param {Array} vals - interleaved [re,im,...] for column-major elements
* @param {integer} N - matrix dimension
* @returns {Complex128Array} matrix
*/
function makeMatrix( vals, N ) {
	const buf = new Complex128Array( N * N );
	const v = reinterpret( buf, 0 );
	let i;
	for ( i = 0; i < vals.length; i++ ) {
		v[ i ] = vals[ i ];
	}
	return buf;
}

/**
* Creates a Complex128Array vector from flat Float64 interleaved array.
*
* @private
* @param {Array} vals - interleaved [re,im,...]
* @returns {Complex128Array} vector
*/
function makeVector( vals ) {
	const buf = new Complex128Array( vals.length / 2 );
	const v = reinterpret( buf, 0 );
	let i;
	for ( i = 0; i < vals.length; i++ ) {
		v[ i ] = vals[ i ];
	}
	return buf;
}

// TESTS //

test( 'zlatrs is a function', function t() {
	assert.strictEqual( typeof zlatrs, 'function' );
});

test( 'zlatrs: N=0 returns immediately', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const x = new Complex128Array( 1 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 1 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 0, A, 1, 1, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
});

test( 'zlatrs: N=1 upper, no-transpose, non-unit', function t() {
	const tc = n_one;
	const A = makeMatrix( [ 5.0, 2.0 ], 1 );
	const x = makeVector( [ 10.0, -3.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 1 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 1, A, 1, 1, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, non-unit, 3x3', function t() {
	const tc = upper_n_nonunit;
	// A upper triangular 3x3 column-major in a 4x4 leading dim = 4
	// In JS: strideA1=1, strideA2=N=3, leading dim matches N
	const A = makeMatrix( [
		2.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,  3.0, 0.5,  0.0, 0.0,
		0.5, 0.0,  1.0, -1.0, 4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
	assertArrayClose( cnorm, tc.cnorm, 1e-14, 'cnorm' );
});

test( 'zlatrs: lower, no-transpose, non-unit, 3x3', function t() {
	const tc = lower_n_nonunit;
	const A = makeMatrix( [
		2.0, 1.0,  1.0, 1.0,  0.5, 0.0,
		0.0, 0.0,  3.0, 0.5,  1.0, -1.0,
		0.0, 0.0,  0.0, 0.0,  4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
	assertArrayClose( cnorm, tc.cnorm, 1e-14, 'cnorm' );
});

test( 'zlatrs: upper, transpose, non-unit, 3x3', function t() {
	const tc = upper_t_nonunit;
	const A = makeMatrix( [
		2.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,  3.0, 0.5,  0.0, 0.0,
		0.5, 0.0,  1.0, -1.0, 4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, conjugate-transpose, non-unit, 3x3', function t() {
	const tc = upper_c_nonunit;
	const A = makeMatrix( [
		2.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,  3.0, 0.5,  0.0, 0.0,
		0.5, 0.0,  1.0, -1.0, 4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: lower, transpose, non-unit, 3x3', function t() {
	const tc = lower_t_nonunit;
	const A = makeMatrix( [
		2.0, 1.0,  1.0, 1.0,  0.5, 0.0,
		0.0, 0.0,  3.0, 0.5,  1.0, -1.0,
		0.0, 0.0,  0.0, 0.0,  4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: lower, conjugate-transpose, non-unit, 3x3', function t() {
	const tc = lower_c_nonunit;
	const A = makeMatrix( [
		2.0, 1.0,  1.0, 1.0,  0.5, 0.0,
		0.0, 0.0,  3.0, 0.5,  1.0, -1.0,
		0.0, 0.0,  0.0, 0.0,  4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, unit diagonal, 3x3', function t() {
	const tc = upper_n_unit;
	const A = makeMatrix( [
		99.0, 99.0,  0.0, 0.0,   0.0, 0.0,
		1.0, 1.0,    99.0, 99.0, 0.0, 0.0,
		0.5, 0.0,    1.0, -1.0,  99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: lower, no-transpose, unit diagonal, 3x3', function t() {
	const tc = lower_n_unit;
	const A = makeMatrix( [
		99.0, 99.0, 1.0, 1.0,   0.5, 0.0,
		0.0, 0.0,   99.0, 99.0, 1.0, -1.0,
		0.0, 0.0,   0.0, 0.0,   99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, normin=Y, 3x3', function t() {
	const tc = upper_n_normin_y;
	const A = makeMatrix( [
		2.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,  3.0, 0.5,  0.0, 0.0,
		0.5, 0.0,  1.0, -1.0, 4.0, -1.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( [ 0.0, 2.0, 2.5 ] );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'yes', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, conjugate-transpose, unit diagonal, 3x3', function t() {
	const tc = upper_c_unit;
	const A = makeMatrix( [
		99.0, 99.0,  0.0, 0.0,   0.0, 0.0,
		1.0, 1.0,    99.0, 99.0, 0.0, 0.0,
		0.5, 0.0,    1.0, -1.0,  99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: lower, conjugate-transpose, unit diagonal, 3x3', function t() {
	const tc = lower_c_unit;
	const A = makeMatrix( [
		99.0, 99.0, 1.0, 1.0,   0.5, 0.0,
		0.0, 0.0,   99.0, 99.0, 1.0, -1.0,
		0.0, 0.0,   0.0, 0.0,   99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, 4x4', function t() {
	const tc = upper_n_4x4;
	// 4x4 upper triangular, column-major
	const A = makeMatrix( [
		3.0, 0.0,   0.0, 0.0,   0.0, 0.0,  0.0, 0.0,
		1.0, 0.5,   4.0, 1.0,   0.0, 0.0,  0.0, 0.0,
		0.0, 1.0,   1.0, 0.0,   2.0, -1.0, 0.0, 0.0,
		0.5, 0.0,   0.0, 0.5,   1.0, 1.0,  5.0, 0.0
	], 4 );
	const x = makeVector( [ 1.0, 1.0, 2.0, 0.0, 0.0, 3.0, 1.0, -2.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 4 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 4, A, 1, 4, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-12, 'x' );
});

test( 'zlatrs: lower, transpose, unit, normin=Y, 3x3', function t() {
	const tc = lower_t_unit_norminy;
	const A = makeMatrix( [
		99.0, 99.0, 1.0, 1.0,   0.5, 0.0,
		0.0, 0.0,   99.0, 99.0, 1.0, -1.0,
		0.0, 0.0,   0.0, 0.0,   99.0, 99.0
	], 3 );
	const x = makeVector( [ 5.0, 1.0, 3.0, -2.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( [ 2.5, 2.0, 0.0 ] );

	const info = zlatrs( 'lower', 'transpose', 'unit', 'yes', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, careful solve (near-singular diag)', function t() {
	const tc = upper_n_careful;
	// Near-singular diagonal forces the careful (non-ztrsv) solve path; the
	// reference scale underflows to 0 and x is a null-space direction.
	const A = makeMatrix( [
		1e-300, 0.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,     1e-300, 0.0, 0.0, 0.0,
		0.5, 0.0,     1.0, -1.0, 1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: lower, no-transpose, careful solve', function t() {
	const tc = lower_n_careful;
	const A = makeMatrix( [
		1e-300, 0.0, 1.0, 1.0,  0.5, 0.0,
		0.0, 0.0,    1e-300, 0.0, 1.0, -1.0,
		0.0, 0.0,    0.0, 0.0,  1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, transpose, careful solve', function t() {
	const tc = upper_t_careful;
	const A = makeMatrix( [
		1e-300, 0.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,     1e-300, 0.0, 0.0, 0.0,
		0.5, 0.0,     1.0, -1.0, 1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, conjugate-transpose, careful solve', function t() {
	const tc = upper_c_careful;
	const A = makeMatrix( [
		1e-300, 0.0,  0.0, 0.0,  0.0, 0.0,
		1.0, 1.0,     1e-300, 0.0, 0.0, 0.0,
		0.5, 0.0,     1.0, -1.0, 1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, unit, careful solve (large off-diag)', function t() {
	const tc = upper_n_unit_careful;
	const A = makeMatrix( [
		99.0, 99.0,  0.0, 0.0,      0.0, 0.0,
		1e+150, 1e+150, 99.0, 99.0, 0.0, 0.0,
		1e+150, 0.0, 1e+150, -1e+150, 99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-10, 'scale' );
	assertArrayClose( xv, tc.x, 1e-10, 'x' );
});

test( 'zlatrs: lower, conjugate-transpose, careful solve', function t() {
	const tc = lower_c_careful;
	const A = makeMatrix( [
		1e-300, 0.0, 1.0, 1.0,  0.5, 0.0,
		0.0, 0.0,    1e-300, 0.0, 1.0, -1.0,
		0.0, 0.0,    0.0, 0.0,  1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( xv, tc.x, 1e-13, 'x' );
});

test( 'zlatrs: upper, no-transpose, tiny-but-nonzero diag with huge x triggers rec scale', function t() {
	// tjj > SMLNUM but tjj < ONE, and xj > tjj*BIGNUM forces rec = 1/xj scaling.
	const A = makeMatrix( [
		1e-10, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,      1e-10, 0.0,  0.0, 0.0,
		0.5, 0.0,      1.0, 0.0,    1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, no-transpose, tiny-but-nonzero diag with huge x triggers rec scale', function t() {
	const A = makeMatrix( [
		1e-10, 0.0,  1.0, 0.0,  0.5, 0.0,
		0.0, 0.0,    1e-10, 0.0, 1.0, 0.0,
		0.0, 0.0,    0.0, 0.0,  1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, transpose, tiny-but-nonzero diag with huge x', function t() {
	const A = makeMatrix( [
		1e-10, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,      1e-10, 0.0,  0.0, 0.0,
		0.5, 0.0,      1.0, 0.0,    1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, conjugate-transpose, tiny-but-nonzero diag with huge x', function t() {
	const A = makeMatrix( [
		1e-10, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.5,      1e-10, 0.0,  0.0, 0.0,
		0.5, 0.0,      1.0, -0.3,   1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: huge CNORM triggers tscal scaling (upper)', function t() {
	// Very large off-diagonal column makes CNORM huge enough to require tscal != 1.
	// Need CNORM > BIGNUM*HALF ~ 5e291 but <= RMAX so tscal scaling path is taken.
	const A = makeMatrix( [
		2.0, 0.0,      0.0, 0.0,      0.0, 0.0,
		1e300, 0.0,    3.0, 0.0,      0.0, 0.0,
		1e300, 0.0,    1e300, 0.0,    4.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: huge CNORM triggers tscal scaling (lower)', function t() {
	const A = makeMatrix( [
		2.0, 0.0,      1e300, 0.0,    1e300, 0.0,
		0.0, 0.0,      3.0, 0.0,      1e300, 0.0,
		0.0, 0.0,      0.0, 0.0,      4.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, transpose, tiny diag with huge x', function t() {
	const A = makeMatrix( [
		1e-10, 0.0,  1.0, 0.0,  0.5, 0.0,
		0.0, 0.0,    1e-10, 0.0, 1.0, 0.0,
		0.0, 0.0,    0.0, 0.0,  1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, conjugate-transpose, tiny diag with huge x', function t() {
	const A = makeMatrix( [
		1e-10, 0.0,  1.0, 0.5,  0.5, 0.0,
		0.0, 0.0,    1e-10, 0.0, 1.0, -0.3,
		0.0, 0.0,    0.0, 0.0,  1e-10, 0.0
	], 3 );
	const x = makeVector( [ 1e290, 0.0, 1e290, 0.0, 1e290, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, transpose, large diagonal triggers uscal division', function t() {
	// |tjjs| > 1 within careful path forces uscal = 1/tjjs branch (lines 134-160 / 559-568).
	// Very large diagonal + huge CNORM forces both careful path and uscal != tscal.
	const A = makeMatrix( [
		1e150, 0.0,    0.0, 0.0,    0.0, 0.0,
		1e300, 0.0,    1e150, 0.0,  0.0, 0.0,
		1e300, 0.0,    1e300, 0.0,  1e150, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, conjugate-transpose, large diagonal triggers uscal division', function t() {
	const A = makeMatrix( [
		1e150, 0.0,    0.0, 0.0,    0.0, 0.0,
		1e300, 0.0,    1e150, 0.5,  0.0, 0.0,
		1e300, 0.0,    1e300, 0.0,  1e150, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, transpose, large diagonal triggers uscal division', function t() {
	const A = makeMatrix( [
		1e150, 0.0,  1e300, 0.0,  1e300, 0.0,
		0.0, 0.0,    1e150, 0.0,  1e300, 0.0,
		0.0, 0.0,    0.0, 0.0,    1e150, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, conjugate-transpose, large diagonal triggers uscal division', function t() {
	const A = makeMatrix( [
		1e150, 0.0,  1e300, 0.5,  1e300, 0.0,
		0.0, 0.0,    1e150, 0.0,  1e300, -0.3,
		0.0, 0.0,    0.0, 0.0,    1e150, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: huge initial xmax triggers pre-scaling (no-transpose)', function t() {
	// xmax > BIGNUM*HALF before solve forces zdscal of x.
	const A = makeMatrix( [
		1e-300, 0.0,   0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,      1e-300, 0.0, 0.0, 0.0,
		1.0, 0.0,      1.0, 0.0,    1e-300, 0.0
	], 3 );
	const x = makeVector( [ 1e305, 0.0, 1e305, 0.0, 1e305, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatrs: lower, no-transpose, unit, careful path (huge off-diag)', function t() {
	// Mirror of upper_n_unit_careful, but for lower triangle.
	const A = makeMatrix( [
		99.0, 99.0, 1e150, 1e150,    1e150, 0.0,
		0.0, 0.0,   99.0, 99.0,      1e150, -1e150,
		0.0, 0.0,   0.0, 0.0,        99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, transpose, unit, careful path', function t() {
	const A = makeMatrix( [
		99.0, 99.0,    0.0, 0.0,        0.0, 0.0,
		1e150, 1e150,  99.0, 99.0,      0.0, 0.0,
		1e150, 0.0,    1e150, -1e150,   99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: upper, conjugate-transpose, unit, careful path', function t() {
	const A = makeMatrix( [
		99.0, 99.0,    0.0, 0.0,        0.0, 0.0,
		1e150, 1e150,  99.0, 99.0,      0.0, 0.0,
		1e150, 0.0,    1e150, -1e150,   99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, transpose, unit, careful path', function t() {
	const A = makeMatrix( [
		99.0, 99.0,  1e150, 1e150,  1e150, 0.0,
		0.0, 0.0,    99.0, 99.0,    1e150, -1e150,
		0.0, 0.0,    0.0, 0.0,      99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: lower, conjugate-transpose, unit, careful path', function t() {
	const A = makeMatrix( [
		99.0, 99.0,  1e150, 1e150,  1e150, 0.0,
		0.0, 0.0,    99.0, 99.0,    1e150, -1e150,
		0.0, 0.0,    0.0, 0.0,      99.0, 99.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const xv = reinterpret( x, 0 );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'conjugate-transpose', 'unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( xv[ 0 ] ) && isFinite( xv[ 2 ] ) && isFinite( xv[ 4 ] ), 'x finite' );
});

test( 'zlatrs: zero-diagonal triggers singular branch (no-transpose, upper)', function t() {
	// Non-unit with zero on diagonal forces tjj==0 path (lines 502-512).
	const A = makeMatrix( [
		2.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		0.5, 0.0,    1.0, 0.0,    3.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0, 'singular -> scale=0' );
});

test( 'zlatrs: zero-diagonal triggers singular branch (no-transpose, lower)', function t() {
	const A = makeMatrix( [
		2.0, 0.0,    1.0, 0.0,    0.5, 0.0,
		0.0, 0.0,    0.0, 0.0,    1.0, 0.0,
		0.0, 0.0,    0.0, 0.0,    3.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0, 'singular -> scale=0' );
});

test( 'zlatrs: zero-diagonal triggers singular branch (transpose, upper)', function t() {
	const A = makeMatrix( [
		2.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		0.5, 0.0,    1.0, 0.0,    3.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0, 'singular -> scale=0' );
});

test( 'zlatrs: zero-diagonal triggers singular branch (conjugate-transpose, upper)', function t() {
	const A = makeMatrix( [
		2.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		1.0, 0.0,    0.0, 0.0,    0.0, 0.0,
		0.5, 0.0,    1.0, 0.0,    3.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	const info = zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0, 'singular -> scale=0' );
});

test( 'zlatrs: huge CNORM that overflows RMAX (upper)', function t() {
	// dzasum of huge values overflows -> tmax becomes Infinity > RMAX,
	// triggers the element-wise recompute path (lines 277-318).
	const A = makeMatrix( [
		2.0, 0.0,      0.0, 0.0,      0.0, 0.0,
		1e308, 0.0,    3.0, 0.0,      0.0, 0.0,
		1e308, 0.0,    1e308, 0.0,    4.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	// Pre-load CNORM with overflow values via normin='yes' so we hit the BIGNUM*HALF < tmax path.
	cnorm[ 0 ] = 0.0;
	cnorm[ 1 ] = 1e308;
	cnorm[ 2 ] = 2e308; // Infinity once doubled
	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'yes', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatrs: huge CNORM that overflows RMAX (lower)', function t() {
	const A = makeMatrix( [
		2.0, 0.0,      1e308, 0.0,    1e308, 0.0,
		0.0, 0.0,      3.0, 0.0,      1e308, 0.0,
		0.0, 0.0,      0.0, 0.0,      4.0, 0.0
	], 3 );
	const x = makeVector( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const cnorm = new Float64Array( 3 );

	cnorm[ 0 ] = 2e308;
	cnorm[ 1 ] = 1e308;
	cnorm[ 2 ] = 0.0;
	const info = zlatrs( 'lower', 'no-transpose', 'non-unit', 'yes', 3, A, 1, 3, 0, x, 1, 0, scale, cnorm, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatrs: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zlatrs( 'invalid', 'no-transpose', 'non-unit', 'no', 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatrs: throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zlatrs( 'upper', 'bad', 'non-unit', 'no', 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatrs: throws TypeError for invalid diag', function t() {
	assert.throws( function throws() {
		zlatrs( 'upper', 'no-transpose', 'bad', 'no', 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatrs: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', -1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});


// Regression: the growth-bound loop for the non-transposed, non-unit solve
// left early (Fortran `GO TO`) but then still applied `grow = xbnd`, so a
// solution that would overflow was routed to the unscaled fast path and
// returned NaN with scale = 1 (see test/harness/LEARNINGS.md, 2026-11-18).
function stressEntry( i, j ) {
	if ( i === j ) {
		return 2.0;
	}
	return 1.0e40 * ( ( ( i + ( 2 * j ) ) % 5 ) - 1.5 );
}

function stressSolve( uplo, trans, diag ) {
	const N = 12;
	let i, j;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( uplo === 'upper' ) ? i <= j : i >= j ) {
				Av[ 2 * ( i + ( j * N ) ) ] = stressEntry( i, j );
				Av[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = 0.5 * stressEntry( j, i );
			}
		}
	}
	const x = new Complex128Array( N );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < N; i++ ) {
		xv[ 2 * i ] = 1.0;
	}
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( N );
	zlatrs( uplo, trans, diag, 'no', N, A, 1, N, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.ok( scale[ 0 ] > 0.0 && scale[ 0 ] < 1.0, uplo + ' ' + trans + ' ' + diag + ': solution was rescaled (scale = ' + scale[ 0 ] + ')' );
	for ( i = 0; i < 2 * N; i++ ) {
		assert.ok( Number.isFinite( xv[ i ] ), uplo + ' ' + trans + ' ' + diag + ': x[' + i + '] is finite (got ' + xv[ i ] + ')' );
	}
}

test( 'zlatrs: no-transpose non-unit solve rescales instead of overflowing (upper)', function t() {
	stressSolve( 'upper', 'no-transpose', 'non-unit' );
});

test( 'zlatrs: no-transpose non-unit solve rescales instead of overflowing (lower)', function t() {
	stressSolve( 'lower', 'no-transpose', 'non-unit' );
});

test( 'zlatrs: every trans x diag x uplo solve rescales instead of overflowing (careful path)', function t() {
	const TRANS = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
	const UPLO = [ 'upper', 'lower' ];
	const DIAG = [ 'non-unit', 'unit' ];
	TRANS.forEach( function eachTrans( trans ) {
		UPLO.forEach( function eachUplo( uplo ) {
			DIAG.forEach( function eachDiag( diag ) {
				stressSolve( uplo, trans, diag );
			});
		});
	});
});

test( 'zlatrs: careful-path scale uses BIGNUM built from DLAMCH(\'Precision\') (ticket 0089)', function t() {
	// Reference (zlatrs.f), N = 1, A = [1], b = [6e299 + 8e299i], upper, no-transpose, non-unit, normin = 'no':
	// SMLNUM = DLAMCH('Safe minimum')/DLAMCH('Precision') = 2^-1022/2^-52 = 2^-970, BIGNUM = 2^970.
	// CNORM(1) = 0, so TSCAL = 1. XMAX = CABS2(b) = 3e299 + 4e299 = 7e299. GROW = HALF/XMAX ~ 7e-301 <= SMLNUM (~1e-292), so the careful path runs.
	// XMAX > BIGNUM*HALF = 2^969, so SCALE = (BIGNUM*HALF)/XMAX = 2^969/7e299 ~ 7.13e-9; the division by A(1,1) = 1 needs no further rescaling.
	// With DLAMCH('Epsilon') = 2^-53, BIGNUM would be 2^969 and SCALE half as large.
	const A = new Complex128Array( [ 1.0, 0.0 ] );
	const x = new Complex128Array( [ 6e299, 8e299 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const expected = Math.pow( 2.0, 969 ) / ( ( 6e299 / 2.0 ) + ( 8e299 / 2.0 ) );
	const info = zlatrs( 'upper', 'no-transpose', 'non-unit', 'no', 1, A, 1, 1, 0, x, 1, 0, scale, CNORM, 1, 0 ); // eslint-disable-line max-len
	const xv = reinterpret( x, 0 );
	assert.equal( info, 0 );
	assert.ok( Math.abs( scale[ 0 ] - expected ) <= 1e-15 * expected, 'scale: expected ' + expected + ', got ' + scale[ 0 ] ); // eslint-disable-line max-len
	assert.ok( Math.abs( xv[ 0 ] - ( 6e299 * expected ) ) <= 1e-15 * 6e299 * expected, 'x re: ' + xv[ 0 ] ); // eslint-disable-line max-len
	assert.ok( Math.abs( xv[ 1 ] - ( 8e299 * expected ) ) <= 1e-15 * 8e299 * expected, 'x im: ' + xv[ 1 ] ); // eslint-disable-line max-len
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x TRANS x DIAG x NORMIN, inputs
// from eleven families (well conditioned, diagonal below SMLNUM, small diagonal
// with a huge right-hand side, column norms above BIGNUM with and without a
// huge diagonal, one zero diagonal, log-uniform magnitudes, large
// off-diagonals, off-diagonals near BIGNUM / N, a column whose CABS1 overflows)
// with random phases, and the reference outputs x, scale and CNORM
// (`test/fortran/test_zlatrs.f90`), which the JS matches bit for bit (the same
// operations in the same order). `A` holds the stored triangle column by
// column; an infinite entry of A is written as 0 and listed in `Ainf`, and a
// column norm of +Inf (family 11's restored CNORM, or a caller's CNORM) is
// written as -1. Each
// case runs three times: column-major with the reference's LDA,
// everything outside the triangle (and the diagonal when DIAG = 'U') NaN and a
// sentinel tail past x and CNORM; then a padded, strided, offset layout and a
// row-major layout, which must agree with the first bit for bit. Their
// sentinel is near BIGNUM, so a read past the end of x changes the scaling and
// the result.

/**
* Reads a fixture column norm: the Fortran writes +Inf, which JSON cannot hold, as -1.
*
* @private
* @param {number} v - fixture value
* @returns {number} column norm
*/
function infinity( v ) {
	return ( v === -1.0 ) ? Infinity : v;
}

/**
* Returns whether entry (i,j) is stored and referenced for a battery case.
*
* @private
* @param {Object} tc - test case
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
* @returns {boolean} boolean
*/
function isStored( tc, i, j ) {
	return ( tc.uplo === 'U' ) ? i <= j : i >= j;
}

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`pad`, `sx`, `ox`, `sc`, `oc`, `sa1`, `sa2`, `len`, `oa`, `fill`)
* @returns {Object} results
*/
function solveBattery( tc, lay ) {
	const trans = { 'N': 'no-transpose', 'T': 'transpose', 'C': 'conjugate-transpose' };
	const N = tc.N;
	const A = new Complex128Array( lay.len );
	const x = new Complex128Array( lay.ox + ( lay.sx * N ) + lay.pad );
	const CNORM = new Float64Array( lay.oc + ( lay.sc * N ) + lay.pad );
	const scale = new Float64Array([ -1.0 ]);
	const av = reinterpret( A, 0 );
	const xv = reinterpret( x, 0 );
	let info;
	let ia;
	let k;
	let i;
	let j;
	av.fill( NaN );
	xv.fill( lay.fill );
	const vals = tc.A.slice();
	if ( tc.Ainf ) {
		for ( k = 0; k < tc.Ainf.length; k++ ) {
			vals[ tc.Ainf[ k ] ] = Infinity;
		}
	}
	CNORM.fill( lay.fill );
	k = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( isStored( tc, i, j ) ) {
				if ( i !== j || tc.diag === 'N' ) {
					ia = 2 * ( lay.oa + ( i * lay.sa1 ) + ( j * lay.sa2 ) );
					av[ ia ] = vals[ k ];
					av[ ia + 1 ] = vals[ k + 1 ];
				}
				k += 2;
			}
		}
		xv[ 2 * ( lay.ox + ( j * lay.sx ) ) ] = tc.x0[ 2 * j ];
		xv[ ( 2 * ( lay.ox + ( j * lay.sx ) ) ) + 1 ] = tc.x0[ ( 2 * j ) + 1 ];
		CNORM[ lay.oc + ( j * lay.sc ) ] = infinity( tc.cnorm0[ j ] );
	}
	info = zlatrs( ( tc.uplo === 'U' ) ? 'upper' : 'lower', trans[ tc.trans ], ( tc.diag === 'N' ) ? 'non-unit' : 'unit', ( tc.normin === 'N' ) ? 'no' : 'yes', N, A, lay.sa1, lay.sa2, lay.oa, x, lay.sx, lay.ox, scale, CNORM, lay.sc, lay.oc );
	return {
		'info': info,
		'scale': scale[ 0 ],
		'x': xv,
		'CNORM': CNORM
	};
}

/**
* Returns the entries of a strided vector, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Float64Array} v - buffer (for a complex vector, its Float64 view)
* @param {NonNegativeInteger} N - length
* @param {PositiveInteger} s - stride (in elements)
* @param {NonNegativeInteger} o - offset (in elements)
* @param {PositiveInteger} w - element width (1 real, 2 complex)
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries (Float64 values)
*/
function gather( v, N, s, o, w, fill, msg ) {
	const out = [];
	let e;
	let i;
	for ( i = 0; i < v.length; i++ ) {
		e = Math.floor( i / w );
		if ( e >= o && ( e - o ) % s === 0 && ( e - o ) / s < N ) {
			out.push( v[ i ] );
		} else {
			assert.ok( v[ i ] === fill, msg + ': slot ' + i + ' outside the vector was written (' + v[ i ] + ')' );
		}
	}
	return out;
}

test( 'zlatrs.strided: reference battery (x, scale, CNORM; sentinels; layout invariance)', function t() {
	let other;
	let base;
	let lays;
	let tc;
	let xs;
	let cs;
	let k;
	let m;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		base = solveBattery( tc, {
			'pad': 3,
			'sx': 1,
			'ox': 0,
			'sc': 1,
			'oc': 0,
			'sa1': 1,
			'sa2': tc.lda,
			'oa': 0,
			'len': tc.lda * tc.N,
			'fill': 4096.0
		});
		assert.equal( base.info, 0, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		xs = gather( base.x, tc.N, 1, 0, 2, 4096.0, tc.name + ': x' );
		cs = gather( base.CNORM, tc.N, 1, 0, 1, 4096.0, tc.name + ': CNORM' );
		assert.deepStrictEqual( xs, tc.x, tc.name + ': x' );
		assert.deepStrictEqual( cs, tc.cnorm.map( infinity ), tc.name + ': CNORM' );
		lays = [
			{
				'pad': 2,
				'sx': 2,
				'ox': 3,
				'sc': 3,
				'oc': 1,
				'sa1': 1,
				'sa2': tc.N + 3,
				'oa': 2,
				'len': 2 + ( ( tc.N + 3 ) * tc.N ),
				'fill': BIG_SENTINEL
			},
			{
				'pad': 1,
				'sx': 1,
				'ox': 1,
				'sc': 2,
				'oc': 0,
				'sa1': tc.N + 1,
				'sa2': 1,
				'oa': 1,
				'len': 1 + ( ( tc.N + 1 ) * tc.N ),
				'fill': BIG_SENTINEL
			}
		];
		for ( m = 0; m < lays.length; m++ ) {
			other = solveBattery( tc, lays[ m ] );
			assert.ok( Object.is( other.scale, base.scale ), tc.name + ': layout ' + m + ' scale' );
			assert.deepStrictEqual( gather( other.x, tc.N, lays[ m ].sx, lays[ m ].ox, 2, BIG_SENTINEL, tc.name + ': layout ' + m + ' x' ), xs, tc.name + ': layout ' + m + ' x' );
			assert.deepStrictEqual( gather( other.CNORM, tc.N, lays[ m ].sc, lays[ m ].oc, 1, BIG_SENTINEL, tc.name + ': layout ' + m + ' CNORM' ), cs, tc.name + ': layout ' + m + ' CNORM' );
		}
	}
});

/**
* Returns the interleaved column-major N-by-N complex triangle: well scaled, or with a tiny diagonal and large off-diagonal entries, so that the solve must rescale.
*/
function negStrideTriangle( uplo, N, tiny ) {
	const A = new Float64Array( 2 * N * N );
	let s = 7;
	let i, j, k, v, w;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			s = ( s * 48271 ) % 2147483647;
			v = ( ( s / 2147483647 ) * 2.0 ) - 1.0;
			s = ( s * 48271 ) % 2147483647;
			w = ( ( s / 2147483647 ) * 2.0 ) - 1.0;
			k = 2 * ( i + ( j * N ) );
			if ( i === j ) {
				A[ k ] = ( tiny ) ? 1e-150 * ( 1 + i ) : 2.0 + v;
				A[ k + 1 ] = ( tiny ) ? 0.0 : w;
			} else if ( ( uplo === 'upper' ) ? ( i < j ) : ( i > j ) ) {
				A[ k ] = ( tiny ) ? v * 1e10 : v;
				A[ k + 1 ] = ( tiny ) ? w * 1e10 : w;
			}
		}
	}
	return A;
}

/**
* Stores the rows of a column-major interleaved complex matrix (R rows, C columns) in reverse order, for a negative row stride.
*/
function reverseRows( A, R, C ) {
	const out = new Float64Array( A.length );
	let i, j;
	for ( j = 0; j < C; j++ ) {
		for ( i = 0; i < R; i++ ) {
			out[ 2 * ( ( R - 1 - i ) + ( j * R ) ) ] = A[ 2 * ( i + ( j * R ) ) ];
			out[ ( 2 * ( ( R - 1 - i ) + ( j * R ) ) ) + 1 ] = A[ ( 2 * ( i + ( j * R ) ) ) + 1 ];
		}
	}
	return out;
}

test( 'zlatrs: a negative row stride gives the same x, scale and CNORM as a positive one (ticket 0044)', function t() {
	const N = 4;
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
		[ 'no-transpose', 'transpose', 'conjugate-transpose' ].forEach( function eachTrans( trans ) {
			[ false, true ].forEach( function eachScaling( tiny ) {
				check( uplo, trans, tiny );
			});
		});
	});

	function check( uplo, trans, tiny ) {
		const A = negStrideTriangle( uplo, N, tiny );
		const pos = run( A, 1, 0 );
		const neg = run( reverseRows( A, N, N ), -1, N - 1 );
		assert.deepStrictEqual( neg, pos, uplo + ' ' + trans + ( ( tiny ) ? ' rescaled' : '' ) );

		function run( Am, s1, o ) {
			const x = new Complex128Array( [ 1, 0.5, -2, 0, 3, -1, -4, 2 ] );
			const scale = new Float64Array( 1 );
			const CNORM = new Float64Array( N );
			zlatrs( uplo, trans, 'non-unit', 'no', N, new Complex128Array( Am ), s1, N, o, x, 1, 0, scale, CNORM, 1, 0 );
			return [ Array.from( reinterpret( x, 0 ) ), scale[ 0 ], Array.from( CNORM ) ];
		}
	}
});

test( 'zlatrs: signed zeros at the mixed real/complex products (reference bits)', function t() {
	// gfortran forms A(j,j)*TSCAL and -X(j)*TSCAL as complex products with ( TSCAL, +0 ) (ticket 0152). Off-diagonals near 1e150 force the careful solve; the diagonal's imaginary part is +0 (_p) or -0 (_m).
	const UPLOS = [ [ 'U', 'upper' ], [ 'L', 'lower' ] ];
	const TRANS = [ [ 'N', 'no-transpose' ], [ 'T', 'transpose' ], [ 'C', 'conjugate-transpose' ] ];
	const DIAGS = [ [ 'N', 'non-unit' ], [ 'U', 'unit' ] ];
	const SIGNS = [ [ 'p', 0.0 ], [ 'm', -0.0 ] ];
	let scale;
	let CNORM;
	let uplo;
	let trans;
	let diag;
	let key;
	let di;
	let A;
	let x;
	for ( const sg of SIGNS ) {
		di = sg[ 1 ];
		for ( const u of UPLOS ) {
			uplo = u[ 1 ];
			for ( const tr of TRANS ) {
				trans = tr[ 1 ];
				for ( const d of DIAGS ) {
					diag = d[ 1 ];
					key = 'x_' + u[ 0 ] + tr[ 0 ] + d[ 0 ] + '_' + sg[ 0 ];
					A = new Complex128Array( ( uplo === 'upper' ) ? [ 2.0, di, 0.0, 0.0, 0.0, 0.0, 1e150, 0.0, 2.0, di, 0.0, 0.0, 1e150, 0.0, -1e150, 0.0, 2.0, di ] : [ 2.0, di, 1e150, 0.0, 1e150, 0.0, 0.0, 0.0, 2.0, di, -1e150, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, di ] );
					x = new Complex128Array( [ 1.0, -0.0, 2.0, -0.0, 3.0, -0.0 ] );
					scale = new Float64Array( 1 );
					CNORM = new Float64Array( 3 );
					zlatrs( uplo, trans, diag, 'no', 3, A, 1, 3, 0, x, 1, 0, scale, CNORM, 1, 0 );
					assertReference( reinterpret( x, 0 ), signed_zeros[ key ], key );
				}
			}
		}
	}
});
