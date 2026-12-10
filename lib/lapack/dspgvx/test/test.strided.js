/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspgvx from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import itype1_v_a_u from './fixtures/itype1_v_a_u.json' with { type: 'json' };
import itype1_v_a_l from './fixtures/itype1_v_a_l.json' with { type: 'json' };
import itype1_n_a_l from './fixtures/itype1_n_a_l.json' with { type: 'json' };
import itype1_v_v_u from './fixtures/itype1_v_v_u.json' with { type: 'json' };
import itype1_v_i_l from './fixtures/itype1_v_i_l.json' with { type: 'json' };
import itype2_v_a_u from './fixtures/itype2_v_a_u.json' with { type: 'json' };
import itype3_v_a_l from './fixtures/itype3_v_a_l.json' with { type: 'json' };
import itype3_v_i_u from './fixtures/itype3_v_i_u.json' with { type: 'json' };
import itype1_n_v_u from './fixtures/itype1_n_v_u.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import itype2_v_i_l from './fixtures/itype2_v_i_l.json' with { type: 'json' };
import itype1_v_a_l_4x4 from './fixtures/itype1_v_a_l_4x4.json' with { type: 'json' };
import itype1_v_i_l_4x4 from './fixtures/itype1_v_i_l_4x4.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode dsptrd's dlarfg takes its norms from dnrm2, which keeps its own summation order (ticket
* 0133); in the 4x4 index-range case that moves entries of Z at rounding level.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {number} tol - normwise tolerance (default mode), relative to the array's largest |expected|
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	let scale;
	let i;
	if ( EXACT ) {
		assertArrayEqual( actual, expected, msg );
		return;
	}
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Converts a typed array slice to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @param {NonNegativeInteger} start - start index
* @param {NonNegativeInteger} end - end index
* @returns {Array} output array
*/
function toArray( arr, start, end ) {
	const out = [];
	let i;

	for ( i = start; i < end; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Runs dspgvx with standard workspace allocation.
*
* @private
* @param {integer} itype - problem type
* @param {string} jobz - job type
* @param {string} range - range type
* @param {string} uplo - triangle type
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} AP - packed matrix A
* @param {Float64Array} BP - packed matrix B
* @param {number} vl - lower value bound
* @param {number} vu - upper value bound
* @param {integer} il - lower index bound
* @param {integer} iu - upper index bound
* @param {number} abstol - convergence tolerance
* @returns {Object} result with info, M, w, Z, IFAIL
*/
function runDspgvx( itype, jobz, range, uplo, N, AP, BP, vl, vu, il, iu, abstol ) { // eslint-disable-line max-len, max-params
	const m = new Int32Array( 1 );

	const WORK = new Float64Array( Math.max( 256, (8 * N) + 100 ) );
	const IWORK = new Int32Array( (5 * N) + 10 );
	const IFAIL = new Int32Array( N + 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );

	const info = dspgvx( itype, jobz, range, uplo, N, AP, 1, 0, BP, 1, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z,
		'IFAIL': IFAIL
	};
}

// A = [4 2 1; 2 5 3; 1 3 6], B = [4 2 0; 2 5 1; 0 1 3]

/**
* Returns A in upper packed format (3x3).
*
* @private
* @returns {Float64Array} packed upper A
*/
function makeAPUpper3( ) {
	return new Float64Array([ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ]);
}

/**
* Returns A in lower packed format (3x3).
*
* @private
* @returns {Float64Array} packed lower A
*/
function makeAPLower3( ) {
	return new Float64Array([ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ]);
}

/**
* Returns B in upper packed format (3x3).
*
* @private
* @returns {Float64Array} packed upper B
*/
function makeBPUpper3( ) {
	return new Float64Array([ 4.0, 2.0, 5.0, 0.0, 1.0, 3.0 ]);
}

/**
* Returns B in lower packed format (3x3).
*
* @private
* @returns {Float64Array} packed lower B
*/
function makeBPLower3( ) {
	return new Float64Array([ 4.0, 2.0, 0.0, 5.0, 1.0, 3.0 ]);
}

// 4x4 matrices:
// A = [4 1 -2 0; 1 3 0 1; -2 0 5 -1; 0 1 -1 6]
// B = [4 1 0 0; 1 5 1 0; 0 1 6 1; 0 0 1 3]

/**
* Returns A in lower packed format (4x4).
*
* @private
* @returns {Float64Array} packed lower A
*/
function makeAPLower4( ) {
	return new Float64Array([
		4.0,
		1.0,
		-2.0,
		0.0,
		3.0,
		0.0,
		1.0,
		5.0,
		-1.0,
		6.0
	]);
}

/**
* Returns B in lower packed format (4x4).
*
* @private
* @returns {Float64Array} packed lower B
*/
function makeBPLower4( ) {
	return new Float64Array([
		4.0,
		1.0,
		0.0,
		0.0,
		5.0,
		1.0,
		0.0,
		6.0,
		1.0,
		3.0
	]);
}

/**
* Asserts that IFAIL matches a reference fixture's `ifail` in the JS convention: 0-based indices, -1 where the reference stores 0 ('none').
*
* @private
* @param {Int32Array} IFAIL - computed IFAIL
* @param {Object} tc - fixture (no-op when it has no `ifail`)
*/
function assertIfail( IFAIL, tc ) {
	let i;
	if ( !tc.ifail ) {
		return;
	}
	for ( i = 0; i < tc.ifail.length; i++ ) {
		assert.equal( IFAIL[ i ], ( tc.ifail[ i ] === 0 ) ? -1 : tc.ifail[ i ] - 1, 'IFAIL[' + i + '] (reference ' + tc.ifail[ i ] + ')' );
	}
}

// TESTS //

test( 'dspgvx: itype1, V, A, U (all eigenvalues + vectors, upper)', function t() { // eslint-disable-line max-len

	const tc = itype1_v_a_u;
	const r = runDspgvx( 1, 'compute-vectors', 'all', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
});

test( 'dspgvx: itype1, V, A, L (all eigenvalues + vectors, lower)', function t() { // eslint-disable-line max-len

	const tc = itype1_v_a_l;
	const r = runDspgvx( 1, 'compute-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
});

test( 'dspgvx: itype1, N, A, L (eigenvalues only)', function t() {

	const tc = itype1_n_a_l;
	const r = runDspgvx( 1, 'no-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
});

test( 'dspgvx: itype1, V, V, U (value range)', function t() {

	const tc = itype1_v_v_u;
	const r = runDspgvx( 1, 'compute-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype1, V, I, L (index range)', function t() {

	const tc = itype1_v_i_l;
	const r = runDspgvx( 1, 'compute-vectors', 'index', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 1, 2, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype2, V, A, U', function t() {

	const tc = itype2_v_a_u;
	const r = runDspgvx( 2, 'compute-vectors', 'all', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype3, V, A, L', function t() {

	const tc = itype3_v_a_l;
	const r = runDspgvx( 3, 'compute-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype3, V, I, U (index range)', function t() {

	const tc = itype3_v_i_u;
	const r = runDspgvx( 3, 'compute-vectors', 'index', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 2, 3, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype1, N, V, U (eigenvalues only, value range)', function t() {

	const tc = itype1_n_v_u;
	const r = runDspgvx( 1, 'no-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
});

test( 'dspgvx: N=0 quick return', function t() {
	const m = new Int32Array( 1 );

	const AP = new Float64Array( 1 );
	const BP = new Float64Array( 1 );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const IFAIL = new Int32Array( 1 );
	const info = dspgvx( 1, 'compute-vectors', 'all', 'upper', 0, AP, 1, 0, BP, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 0 );
});

test( 'dspgvx: N=1', function t() {

	const tc = n_one;
	const r = runDspgvx( 1, 'compute-vectors', 'all', 'upper', 1, new Float64Array([ 6.0 ]), new Float64Array([ 2.0 ]), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assert.strictEqual( r.Z[ 0 ], tc.Z[ 0 ], 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: non-positive definite B', function t() {

	const tc = not_posdef;
	const r = runDspgvx( 1, 'compute-vectors', 'all', 'lower', 2, new Float64Array([ 1.0, 0.0, 1.0 ]), new Float64Array([ -1.0, 0.0, 1.0 ]), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
});

test( 'dspgvx: itype2, V, I, L (index range)', function t() {

	const tc = itype2_v_i_l;
	const r = runDspgvx( 2, 'compute-vectors', 'index', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 2, 3, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype1, V, A, L, 4x4', function t() {

	const tc = itype1_v_a_l_4x4;
	const r = runDspgvx( 1, 'compute-vectors', 'all', 'lower', 4, makeAPLower4(), makeBPLower4(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 4 * r.M ), tc.Z, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: itype1, V, I, L, 4x4 (index range)', function t() {

	const tc = itype1_v_i_l_4x4;
	const r = runDspgvx( 1, 'compute-vectors', 'index', 'lower', 4, makeAPLower4(), makeBPLower4(), 0, 0, 2, 3, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertFixture( toArray( r.Z, 0, 4 * r.M ), tc.Z, 1e-12, 'Z' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspgvx: IFAIL is 0-based with -1 for none (reference fixture itype1_v_v_u: IFAIL = 0 0)', function t() {

	const tc = itype1_v_v_u;
	const r = runDspgvx( 1, 'compute-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayEqual( toArray( r.w, 0, r.M ), tc.w, 'w' );
	assertArrayEqual( toArray( r.Z, 0, 3 * r.M ), tc.Z, 'Z' );
	assert.deepEqual( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ), tc.ifail.map( function toJs( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	}), 'IFAIL' );
	assert.ok( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ).every( function isNone( v ) {
		return v === -1;
	}), 'every eigenvector converged: IFAIL is -1 (reference 0)' );
});
