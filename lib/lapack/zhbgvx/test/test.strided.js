/* eslint-disable no-restricted-syntax, no-mixed-operators, max-lines, max-params */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhbgvx from './../lib/strided.js';
import base from './../lib/base.js';

// FIXTURES //

import v_a_u_n5_ka2_kb1 from './fixtures/v_a_u_n5_ka2_kb1.json' with { type: 'json' };
import n_a_u_n5_ka2_kb1 from './fixtures/n_a_u_n5_ka2_kb1.json' with { type: 'json' };
import v_a_l_n5_ka2_kb1 from './fixtures/v_a_l_n5_ka2_kb1.json' with { type: 'json' };
import v_v_u_n5_ka2_kb1 from './fixtures/v_v_u_n5_ka2_kb1.json' with { type: 'json' };
import v_i_u_n5_ka2_kb1 from './fixtures/v_i_u_n5_ka2_kb1.json' with { type: 'json' };
import n_v_l_n5_ka2_kb1 from './fixtures/n_v_l_n5_ka2_kb1.json' with { type: 'json' };
import n_i_l_n5_ka2_kb1 from './fixtures/n_i_l_n5_ka2_kb1.json' with { type: 'json' };
import n1_v_a from './fixtures/n1_v_a.json' with { type: 'json' };
import diag_n3 from './fixtures/diag_n3.json' with { type: 'json' };
import v_i_u_n5_fast from './fixtures/v_i_u_n5_fast.json' with { type: 'json' };
import n_i_u_n5_fast from './fixtures/n_i_u_n5_fast.json' with { type: 'json' };
import v_i_u_n5_single from './fixtures/v_i_u_n5_single.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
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
* Returns the upper-band-storage A matrix (N=5, KA=2, LDAB=3) as Complex128Array.
*
* @private
* @returns {Complex128Array} band matrix A
*/
function bandAUpper5() {
	// Band A upper storage, Fortran column-major with LDAB=3
	// Interleaved re/im: row0col0, row1col0, row2col0, row0col1, ...
	return new Complex128Array([
		0,
		0,
		0,
		0,
		10,
		0,
		0,
		0,
		1,
		0.5,
		8,
		0,
		0.5,
		0.1,
		2,
		-0.3,
		6,
		0,
		0.3,
		-0.2,
		1.5,
		0.2,
		9,
		0,
		0.4,
		0.15,
		1,
		-0.4,
		7,
		0
	]);
}

/**
* Returns the lower-band-storage A matrix (N=5, KA=2, LDAB=3) as Complex128Array.
*
* @private
* @returns {Complex128Array} band matrix A
*/
function bandALower5() {
	// Band A lower storage (conjugate of upper off-diags):
	return new Complex128Array([
		10,
		0,
		1,
		-0.5,
		0.5,
		-0.1,
		8,
		0,
		2,
		0.3,
		0.3,
		0.2,
		6,
		0,
		1.5,
		-0.2,
		0.4,
		-0.15,
		9,
		0,
		1,
		0.4,
		0,
		0,
		7,
		0,
		0,
		0,
		0,
		0
	]);
}

/**
* Returns the upper-band-storage B matrix (N=5, KB=1, LDBB=2) as Complex128Array.
*
* @private
* @returns {Complex128Array} band matrix B
*/
function bandBUpper5() {
	// Band B upper storage:
	return new Complex128Array([
		0,
		0,
		4,
		0,
		0.2,
		0.1,
		5,
		0,
		0.3,
		-0.1,
		3,
		0,
		0.1,
		0.05,
		6,
		0,
		0.2,
		-0.1,
		4,
		0
	]);
}

/**
* Returns the lower-band-storage B matrix (N=5, KB=1, LDBB=2) as Complex128Array.
*
* @private
* @returns {Complex128Array} band matrix B
*/
function bandBLower5() {
	// Band B lower storage (conjugate off-diags):
	return new Complex128Array([
		4,
		0,
		0.2,
		-0.1,
		5,
		0,
		0.3,
		0.1,
		3,
		0,
		0.1,
		-0.05,
		6,
		0,
		0.2,
		0.1,
		4,
		0,
		0,
		0
	]);
}

/**
* Runs zhbgvx with standard workspace allocation.
*
* @private
* @param {string} jobz - job type
* @param {string} range - range type
* @param {string} uplo - triangle
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} ka - bandwidth of A
* @param {NonNegativeInteger} kb - bandwidth of B
* @param {Complex128Array} AB - band matrix A
* @param {Complex128Array} BB - band matrix B
* @param {number} vl - lower bound
* @param {number} vu - upper bound
* @param {integer} il - lower index
* @param {integer} iu - upper index
* @param {number} abstol - tolerance
* @returns {Object} results
*/
function runZhbgvx( jobz, range, uplo, N, ka, kb, AB, BB, vl, vu, il, iu, abstol ) { // eslint-disable-line max-len
	const m = new Int32Array( 1 );
	const IWORK = new Int32Array( Math.max( (5 * N) + 10, 1 ) );
	const IFAIL = new Int32Array( Math.max( N, 1 ) );
	const RWORK = new Float64Array( Math.max( (7 * N) + 100, 1 ) );
	const WORK = new Complex128Array( Math.max( N + 10, 1 ) );
	const LDAB = ka + 1;
	const LDBB = kb + 1;
	const w = new Float64Array( Math.max( N, 1 ) );
	const Q = new Complex128Array( Math.max( N * N, 1 ) );
	const Z = new Complex128Array( Math.max( N * N, 1 ) );

	const info = zhbgvx( jobz, range, uplo, N, ka, kb, AB, 1, LDAB, 0, BB, 1, LDBB, 0, Q, 1, N, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z,
		'Zv': reinterpret( Z, 0 ),
		'Q': Q,
		'IFAIL': IFAIL
	};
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

test( 'zhbgvx is a function', function t() {
	assert.equal( typeof zhbgvx, 'function' );
});

test( 'zhbgvx: V, A, U, N=5, KA=2, KB=1 (all eigenvalues + vectors)', function t() { // eslint-disable-line max-len

	const tc = v_a_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'all', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
});

test( 'zhbgvx: N, A, U, N=5, KA=2, KB=1 (all eigenvalues, no vectors)', function t() { // eslint-disable-line max-len

	const tc = n_a_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'no-vectors', 'all', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 );
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, A, L, N=5, KA=2, KB=1 (lower, all eigenvalues + vectors)', function t() { // eslint-disable-line max-len

	const tc = v_a_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runZhbgvx( 'compute-vectors', 'all', 'lower', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, V, U, N=5, KA=2, KB=1 (value range [1.0, 2.5])', function t() { // eslint-disable-line max-len

	const tc = v_v_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'value', 'upper', 5, 2, 1, AB, BB, 1.0, 2.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, I, U, N=5, KA=2, KB=1 (index range 2..4)', function t() {

	const tc = v_i_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 2, 4, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhbgvx: N, V, L, N=5, KA=2, KB=1 (value range, lower, no vectors)', function t() { // eslint-disable-line max-len

	const tc = n_v_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runZhbgvx( 'no-vectors', 'value', 'lower', 5, 2, 1, AB, BB, 1.0, 2.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: N, I, L, N=5, KA=2, KB=1 (single eigenvalue, index 3)', function t() { // eslint-disable-line max-len

	const tc = n_i_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runZhbgvx( 'no-vectors', 'index', 'lower', 5, 2, 1, AB, BB, 0, 0, 3, 3, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: N=0 (quick return)', function t() {

	const AB = new Complex128Array( 1 );
	const BB = new Complex128Array( 1 );
	const r = runZhbgvx( 'no-vectors', 'all', 'upper', 0, 1, 0, AB, BB, 0, 0, 0, 0, 0 );
	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'zhbgvx: N=1, V, A (trivial)', function t() {

	const tc = n1_v_a;
	const AB = new Complex128Array( [ 3.0, 0.0 ] );
	const BB = new Complex128Array( [ 2.0, 0.0 ] );
	const r = runZhbgvx( 'compute-vectors', 'all', 'upper', 1, 0, 0, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhbgvx: KA=KB=0, N=3 (diagonal matrices)', function t() {

	const tc = diag_n3;
	const AB = new Complex128Array( [ 5, 0, 6, 0, 7, 0 ] );
	const BB = new Complex128Array( [ 2, 0, 3, 0, 4, 0 ] );
	const r = runZhbgvx( 'no-vectors', 'all', 'upper', 3, 0, 0, AB, BB, 0, 0, 0, 0, 0 );
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, I, U, N=5, fast path (IL=1, IU=N)', function t() {

	const tc = v_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 5, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhbgvx: N, I, U, N=5, fast path (IL=1, IU=N, no vectors)', function t() {

	const tc = n_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 5, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, I, U, N=5, single eigenvalue (IL=IU=1)', function t() {

	const tc = v_i_u_n5_single;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 1, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhbgvx: IFAIL is 0-based with -1 for none (reference fixture v_i_u_n5_single: IFAIL = 0)', function t() {

	const tc = v_i_u_n5_single;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 1, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assert.deepEqual( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ), tc.ifail.map( function toJs( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	}), 'IFAIL' );
	assert.ok( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ).every( function isNone( v ) {
		return v === -1;
	}), 'every eigenvector converged: IFAIL is -1 (reference 0)' );
});

test( 'base: M is 0 when dstebz rejects vl >= vu, even after a call that found eigenvalues', function t() {
	let r;

	// The first call finds all three eigenvalues (2-sqrt(2), 2, 2+sqrt(2)) through dstebz, leaving 3 in the module-level M array; the second passes vl >= vu, which dstebz rejects before storing M, so the driver must start from M = 0:
	r = run( -10.0, 10.0 );
	assert.equal( r.info, 0, 'info (valid range)' );
	assert.equal( r.M, 3, 'M (valid range)' );
	r = run( 1.0, 0.0 );
	assert.equal( r.info, 0, 'info (vl >= vu)' );
	assert.equal( r.M, 0, 'M (vl >= vu)' );

	function run( vl, vu ) {
		const m = new Int32Array( [ -1 ] );
		const AB = new Complex128Array( [ 0, 0, 2, 0, 1, 0, 2, 0, 1, 0, 2, 0 ] );
		const BB = new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] );
		const info = base( 'no-vectors', 'value', 'upper', 3, 1, 0, AB, 1, 2, 0, BB, 1, 1, 0, new Complex128Array( 9 ), 1, 3, 0, vl, vu, 0, 0, 0, m, new Float64Array( 3 ), 1, 0, new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 100 ), 1, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		return {
			'info': info,
			'M': m[ 0 ]
		};
	}
});
