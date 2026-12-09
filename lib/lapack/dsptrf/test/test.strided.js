/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsptrf from './../lib/strided.js';

// FIXTURES //

import _3x3_upper_spd from './fixtures/3x3_upper_spd.json' with { type: 'json' };
import _3x3_lower_spd from './fixtures/3x3_lower_spd.json' with { type: 'json' };
import _4x4_indef_upper from './fixtures/4x4_indef_upper.json' with { type: 'json' };
import _4x4_indef_lower from './fixtures/4x4_indef_lower.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import _4x4_tridiag_lower from './fixtures/4x4_tridiag_lower.json' with { type: 'json' };
import _4x4_tridiag_upper from './fixtures/4x4_tridiag_upper.json' with { type: 'json' };
import _6x6_rank2_upper from './fixtures/6x6_rank2_upper.json' with { type: 'json' };
import _6x6_rank2_lower from './fixtures/6x6_rank2_lower.json' with { type: 'json' };
import n_one_singular from './fixtures/n_one_singular.json' with { type: 'json' };
import _4x4_offcol_rowmax_upper from './fixtures/4x4_offcol_rowmax_upper.json' with { type: 'json' };
import _4x4_offcol_rowmax_lower from './fixtures/4x4_offcol_rowmax_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise identical (bit for bit, as the Fortran reference).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Converts Fortran 1-based IPIV to 0-based JS IPIV.
* Positive values: subtract 1. Negative values: unchanged (already encodes 0-based via ~kp).
*
* @private
* @param {Array} fipiv - Fortran IPIV array
* @returns {Array} JS IPIV array
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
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

test( 'dsptrf: 3x3_upper_spd', function t() {

	const tc = _3x3_upper_spd;
	const ipiv = new Int32Array( 3 );
	const ap = new Float64Array([
		4, 2, 5, 1, 3, 6
	]);
	const info = dsptrf( 'upper', 3, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 3x3_lower_spd', function t() {

	const tc = _3x3_lower_spd;
	const ipiv = new Int32Array( 3 );
	const ap = new Float64Array([
		4, 2, 1, 5, 3, 6
	]);
	const info = dsptrf( 'lower', 3, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_indef_upper', function t() {

	const tc = _4x4_indef_upper;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([
		0, 1, 0, 2, 4, 0, 3, 5, 6, 0
	]);
	const info = dsptrf( 'upper', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_indef_lower', function t() {

	const tc = _4x4_indef_lower;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([
		0, 1, 2, 3, 0, 4, 5, 0, 6, 0
	]);
	const info = dsptrf( 'lower', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: n_zero', function t() {

	const ipiv = new Int32Array( 1 );
	const ap = new Float64Array( 1 );
	const info = dsptrf( 'lower', 0, ap, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dsptrf: n_one', function t() {

	const tc = n_one;
	const ipiv = new Int32Array( 1 );
	const ap = new Float64Array([ 5 ]);
	const info = dsptrf( 'lower', 1, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: singular', function t() {

	const tc = singular;
	const ipiv = new Int32Array( 2 );
	const ap = new Float64Array([ 0, 0, 0 ]);
	const info = dsptrf( 'lower', 2, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_tridiag_lower', function t() {

	const tc = _4x4_tridiag_lower;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([
		2, -1, 0, 0, 2, -1, 0, 2, -1, 2
	]);
	const info = dsptrf( 'lower', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_tridiag_upper', function t() {

	const tc = _4x4_tridiag_upper;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([
		2, -1, 2, 0, -1, 2, 0, 0, -1, 2
	]);
	const info = dsptrf( 'upper', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: n_one_singular', function t() {

	const tc = n_one_singular;
	const ipiv = new Int32Array( 1 );
	const ap = new Float64Array([ 0 ]);
	const info = dsptrf( 'upper', 1, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 6x6_rank2_upper (2x2-pivot rank-2 update, evaluated left to right as Fortran)', function t() {
	const tc = _6x6_rank2_upper;
	const ipiv = new Int32Array( 6 );
	const ap = new Float64Array([
		-0.004998591253533303, -0.4895833096651283, 0.0010089579951059813, -0.9039012138982775, 0.3322980116504703, 0.004412653539056263, 1.2831714398847762, -1.0376098565699579, -1.0088593712816292, 0.0032447212693489727, 1.49123836082464, -0.556869620274226, 1.6922920510835444, 0.45250256112893233, 0.004623094308014537, 0.1280328761218271, -1.5514510204556635, -1.337300798337581, 1.4854823402760002, -1.0983069812638253, 0.0001474754024052416
	]);
	const info = dsptrf( 'upper', 6, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 6x6_rank2_lower (2x2-pivot rank-2 update, evaluated left to right as Fortran)', function t() {
	const tc = _6x6_rank2_lower;
	const ipiv = new Int32Array( 6 );
	const ap = new Float64Array([
		-0.004998591253533303, -0.4895833096651283, -0.9039012138982775, 1.2831714398847762, 1.49123836082464, 0.1280328761218271, 0.0010089579951059813, 0.3322980116504703, -1.0376098565699579, -0.556869620274226, -1.5514510204556635, 0.004412653539056263, -1.0088593712816292, 1.6922920510835444, -1.337300798337581, 0.0032447212693489727, 0.45250256112893233, 1.4854823402760002, 0.004623094308014537, -1.0983069812638253, 0.0001474754024052416
	]);
	const info = dsptrf( 'lower', 6, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_offcol_rowmax_upper (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_upper;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([ 2, 0.5, 3, 0.2, 10, 1, 0.3, 0.4, 1, 0.01 ]);
	const info = dsptrf( 'upper', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsptrf: 4x4_offcol_rowmax_lower (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_lower;
	const ipiv = new Int32Array( 4 );
	const ap = new Float64Array([ 0.01, 1, 0.4, 0.3, 1, 10, 0.2, 3, 0.5, 2 ]);
	const info = dsptrf( 'lower', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayEqual( ap, tc.ap, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});
