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

test( 'zhbgvx: V, I, U, N=5, KA=2, KB=1 (index range il=1, iu=3)', function t() {

	const tc = v_i_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 3, 0 ); // eslint-disable-line max-len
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

test( 'zhbgvx: N, I, L, N=5, KA=2, KB=1 (single eigenvalue, index il=iu=2)', function t() { // eslint-disable-line max-len

	const tc = n_i_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runZhbgvx( 'no-vectors', 'index', 'lower', 5, 2, 1, AB, BB, 0, 0, 2, 2, 0 ); // eslint-disable-line max-len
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

test( 'zhbgvx: V, I, U, N=5, fast path (il=0, iu=N-1)', function t() {

	const tc = v_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 4, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Zv, 0, 2 * 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhbgvx: N, I, U, N=5, fast path (il=0, iu=N-1, no vectors)', function t() {

	const tc = n_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 4, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'zhbgvx: V, I, U, N=5, single eigenvalue (il=iu=0)', function t() {

	const tc = v_i_u_n5_single;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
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
	const r = runZhbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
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

// 0-based index range: validation and the full-range shortcut (ticket 0174) //

/**
* Returns an N-by-N Hermitian band matrix (bandwidth 2) with tightly clustered eigenvalues (real diagonal near 1, small complex off-diagonals), in lower band storage (`LDAB = 3`).
*
* @private
* @param {PositiveInteger} N - order
* @returns {Complex128Array} band matrix
*/
function clusteredBandLower( N ) {
	const AB = new Complex128Array( 3 * N );
	const v = reinterpret( AB, 0 );
	let j;
	let k;

	for ( j = 0; j < N; j++ ) {
		v[ 2 * j * 3 ] = 1.0 + ( 1e-9 * j );
		for ( k = 1; k <= 2 && j + k < N; k++ ) {
			v[ 2 * ( k + ( j * 3 ) ) ] = Math.sin( ( j + k + 1 ) * ( j + 3 ) ) * 1e-3;
			v[ ( 2 * ( k + ( j * 3 ) ) ) + 1 ] = Math.cos( ( j + k + 2 ) * ( j + 5 ) ) * 1e-3;
		}
	}
	return AB;
}

/**
* Returns an N-by-N Hermitian positive definite tridiagonal matrix (2 on the diagonal, 0.5+0.1i below it) in lower band storage (`LDBB = 2`).
*
* @private
* @param {PositiveInteger} N - order
* @returns {Complex128Array} band matrix
*/
function hpdBandLower( N ) {
	const BB = new Complex128Array( 2 * N );
	const v = reinterpret( BB, 0 );
	let j;

	for ( j = 0; j < N; j++ ) {
		v[ 4 * j ] = 2.0;
		if ( j + 1 < N ) {
			v[ ( 4 * j ) + 2 ] = 0.5;
			v[ ( 4 * j ) + 3 ] = 0.1;
		}
	}
	return BB;
}

/**
* Expands a lower Hermitian band matrix to a full interleaved column-major matrix.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} k - bandwidth
* @param {Complex128Array} AB - band matrix (`LDAB = k+1`)
* @returns {Float64Array} full matrix (interleaved)
*/
function lowerBandToDense( N, k, AB ) {
	const v = reinterpret( AB, 0 );
	const A = new Float64Array( 2 * N * N );
	let ib;
	let i;
	let j;

	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min( N - 1, j + k ); i++ ) {
			ib = 2 * ( ( i - j ) + ( j * ( k + 1 ) ) );
			A[ 2 * ( i + ( j * N ) ) ] = v[ ib ];
			A[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = v[ ib + 1 ];
			A[ 2 * ( j + ( i * N ) ) ] = v[ ib ];
			A[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -v[ ib + 1 ];
		}
	}
	return A;
}

/**
* Returns the largest residual `max |A*z_j - w_j*B*z_j|` over the first `M` eigenpairs, and asserts each eigenvector is B-normalized (`z^H*B*z = 1`).
*
* @private
* @param {Float64Array} A - full Hermitian matrix (interleaved, column-major)
* @param {Float64Array} B - full Hermitian positive definite matrix (interleaved, column-major)
* @param {Object} r - result of `runZhbgvx`
* @param {NonNegativeInteger} N - order
* @returns {number} largest residual
*/
function maxResidual( A, B, r, N ) {
	const Z = r.Zv;
	let worst = 0.0;
	let nrm;
	let sr;
	let si;
	let br;
	let bi;
	let zr;
	let zi;
	let ia;
	let i;
	let j;
	let k;

	for ( j = 0; j < r.M; j++ ) {
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			sr = 0.0;
			si = 0.0;
			br = 0.0;
			bi = 0.0;
			for ( k = 0; k < N; k++ ) {
				ia = 2 * ( i + ( k * N ) );
				zr = Z[ 2 * ( k + ( j * N ) ) ];
				zi = Z[ ( 2 * ( k + ( j * N ) ) ) + 1 ];
				sr += ( A[ ia ] * zr ) - ( A[ ia + 1 ] * zi );
				si += ( A[ ia ] * zi ) + ( A[ ia + 1 ] * zr );
				br += ( B[ ia ] * zr ) - ( B[ ia + 1 ] * zi );
				bi += ( B[ ia ] * zi ) + ( B[ ia + 1 ] * zr );
			}
			worst = Math.max( worst, Math.hypot( sr - ( r.w[ j ] * br ), si - ( r.w[ j ] * bi ) ) );
			zr = Z[ 2 * ( i + ( j * N ) ) ];
			zi = Z[ ( 2 * ( i + ( j * N ) ) ) + 1 ];
			nrm += ( zr * br ) + ( zi * bi );
		}
		assert.ok( Math.abs( nrm - 1.0 ) <= 1e-12, 'column ' + j + ' is B-normalized' );
	}
	return worst;
}

/**
* Runs zhbgvx (lower, KA=2, KB=1) on the clustered test pencil of order 12.
*
* @private
* @param {string} jobz - job type
* @param {string} range - range type
* @param {number} vl - lower value bound
* @param {number} vu - upper value bound
* @param {integer} il - lower index bound (0-based)
* @param {integer} iu - upper index bound (0-based)
* @returns {Object} results
*/
function runPencil( jobz, range, vl, vu, il, iu ) {
	return runZhbgvx( jobz, range, 'lower', 12, 2, 1, clusteredBandLower( 12 ), hpdBandLower( 12 ), vl, vu, il, iu, 0 );
}

test( 'zhbgvx: index range bounds are 0-based (il in [0, N-1], iu in [il, N-1])', function t() {
	let r;

	assert.throws( function throws() {
		runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, -1, 4, 0 );
	}, /Twenty-first argument is invalid/ );
	assert.throws( function throws() {
		runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 5, 4, 0 );
	}, /Twenty-first argument is invalid/ );
	assert.throws( function throws() {
		runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 0, 5, 0 );
	}, /Twenty-second argument is invalid/ );
	assert.throws( function throws() {
		runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 3, 2, 0 );
	}, /Twenty-second argument is invalid/ );

	// The extreme valid ranges, against the all-eigenvalue fixture:
	r = runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 4, 4, 0 );
	assert.equal( r.info, 0, 'info (il = iu = N-1)' );
	assert.equal( r.M, 1, 'M (il = iu = N-1)' );
	assertClose( r.w[ 0 ], n_a_u_n5_ka2_kb1.W[ 4 ], 1e-13, 'largest eigenvalue' );
	r = runZhbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 0, 0, 0 );
	assert.equal( r.info, 0, 'info (il = iu = 0)' );
	assert.equal( r.M, 1, 'M (il = iu = 0)' );
	assertClose( r.w[ 0 ], n_a_u_n5_ka2_kb1.W[ 0 ], 1e-13, 'smallest eigenvalue' );

	// N = 0 takes il = 0, iu = -1:
	r = runZhbgvx( 'compute-vectors', 'index', 'upper', 0, 0, 0, new Complex128Array( 1 ), new Complex128Array( 1 ), 0, 0, 0, -1, 0 );
	assert.equal( r.info, 0, 'info (N = 0)' );
	assert.equal( r.M, 0, 'M (N = 0)' );
});

test( 'zhbgvx: index range il=0, iu=N-1 takes the same path as range "all" (bitwise identical w and Z)', function t() {
	const N = 12;
	const all = runPencil( 'compute-vectors', 'all', 0, 0, 0, 0 );
	const full = runPencil( 'compute-vectors', 'index', 0, 0, 0, N - 1 );
	const bisect = runPencil( 'compute-vectors', 'value', 0.0, 2.0, 0, 0 );
	let i;

	assert.equal( all.info, 0, 'info (all)' );
	assert.equal( full.info, 0, 'info (index)' );
	assert.equal( full.M, N, 'M' );
	assert.deepEqual( Array.from( full.w ), Array.from( all.w ), 'w' );
	assert.deepEqual( Array.from( full.Zv ), Array.from( all.Zv ), 'Z' );

	// The bisection/inverse-iteration path gives the same spectrum but not the same bits, so the comparison above tells the paths apart:
	assert.equal( bisect.M, N, 'M (bisection)' );
	for ( i = 0; i < N; i++ ) {
		assertClose( bisect.w[ i ], all.w[ i ], 1e-12, 'w (bisection)[' + i + ']' );
	}
	assert.notDeepEqual( Array.from( bisect.w ), Array.from( all.w ), 'bisection differs in the last bits' );
});

test( 'zhbgvx: index ranges il=0, iu=N-2 and il=1, iu=N-1 compute N-1 eigenpairs by bisection', function t() {
	const N = 12;
	const A = lowerBandToDense( N, 2, clusteredBandLower( N ) );
	const B = lowerBandToDense( N, 1, hpdBandLower( N ) );
	const all = runPencil( 'no-vectors', 'all', 0, 0, 0, 0 );
	const lo = runPencil( 'compute-vectors', 'index', 0, 0, 0, N - 2 );
	const hi = runPencil( 'compute-vectors', 'index', 0, 0, 1, N - 1 );
	let i;

	assert.equal( lo.info, 0, 'info (lo)' );
	assert.equal( hi.info, 0, 'info (hi)' );
	assert.equal( lo.M, N - 1, 'M (lo)' );
	assert.equal( hi.M, N - 1, 'M (hi)' );
	for ( i = 0; i < N - 1; i++ ) {
		assertClose( lo.w[ i ], all.w[ i ], 1e-12, 'w (lo)[' + i + ']' );
		assertClose( hi.w[ i ], all.w[ i + 1 ], 1e-12, 'w (hi)[' + i + ']' );
	}
	assert.ok( maxResidual( A, B, lo, N ) <= 1e-13, 'residual (lo)' );
	assert.ok( maxResidual( A, B, hi, N ) <= 1e-13, 'residual (hi)' );

	// Only N-1 columns of Z are written:
	assert.deepEqual( Array.from( lo.Zv.slice( 2 * N * ( N - 1 ) ) ), new Array( 2 * N ).fill( 0.0 ), 'Z (lo) last column' );
	assert.deepEqual( Array.from( hi.Zv.slice( 2 * N * ( N - 1 ) ) ), new Array( 2 * N ).fill( 0.0 ), 'Z (hi) last column' );
});
