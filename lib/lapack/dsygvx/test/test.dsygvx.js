/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsygvx from './../lib/dsygvx.js';
import { computeOptimalWorkSize } from './../lib/base.js';


// TESTS //

test( 'dsygvx is a function', function t() {
	assert.strictEqual( typeof dsygvx, 'function', 'is a function' );
});

test( 'dsygvx has expected arity', function t() {
	assert.strictEqual( dsygvx.length, 24, 'has expected arity' );
});

test( 'dsygvx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dsygvx( 'column-major', 2, 2, 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dsygvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dsygvx( 'column-major', 2, 'no-vectors', 'all', 'upper', -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, RangeError );
});


/**
* Returns an N-by-N column-major symmetric matrix (diagonally dominant, so positive definite, when `shift` is large).
*
* @private
* @param {NonNegativeInteger} N - order
* @param {number} shift - diagonal shift
* @returns {Float64Array} matrix
*/
function matrix( N, shift ) {
	const A = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ i + ( j * N ) ] = ( 1.0 / ( 1 + Math.abs( i - j ) ) ) + ( ( i === j ) ? shift + ( 0.1 * i ) : 0.0 );
		}
	}
	return A;
}

/**
* Runs the routine at the given order with the given workspace.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {(Float64Array|null)} WORK - workspace
* @returns {Object} outputs
*/
function run( N, WORK ) {
	const A = matrix( N, 2.0 );
	const w = new Float64Array( N );
	const Bm = matrix( N, N );
	const Z = new Float64Array( N * N );
	const m = new Int32Array( 1 );
	const IFAIL = new Int32Array( N );
	const info = dsygvx( 'column-major', 1, 'compute-vectors', 'all', 'lower', N, A, N, Bm, N, 0.0, 0.0, 0, 0, 0.0, m, w, 1, Z, N, WORK, null, IFAIL, 1 );
	return {
		'info': info,
		'w': w,
		'vectors': Z
	};
}

test( 'dsygvx: computeOptimalWorkSize returns the reference LWKOPT (max( 8*N, (NB+3)*N ), NB = 32 from ILAENV)', function t() {
	assert.strictEqual( computeOptimalWorkSize( 'lower', 0 ), 1, 'lower, 0' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 1 ), 35, 'lower, 1' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 10 ), 350, 'lower, 10' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 40 ), 1400, 'lower, 40' );
	assert.strictEqual( computeOptimalWorkSize( 'upper', 40 ), 1400, 'upper, 40' );
});

test( 'dsygvx: a null WORK allocates the reference LWKOPT, so the result is bit-identical to a caller-supplied LWKOPT workspace (N = 40, past the DSYTRD/ZHETRD crossover)', function t() {
	const N = 40;
	const expected = run( N, new Float64Array( ( 32 + 3 ) * N ) );
	const actual = run( N, null );
	assert.strictEqual( actual.info, 0, 'info' );
	assert.strictEqual( expected.info, 0, 'expected info' );
	assert.deepStrictEqual( actual.w, expected.w, 'eigenvalues' );
	assert.deepStrictEqual( actual.vectors, expected.vectors, 'eigenvectors' );
});

test( 'dsygvx: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
	const N = 4;
	assert.throws( function bad() {
		runIndex( N, -1, 2 );
	}, /Thirteenth argument/, 'il = -1' );
	assert.throws( function bad() {
		runIndex( N, N, N );
	}, /Thirteenth argument/, 'il = N' );
	assert.throws( function bad() {
		runIndex( N, 0, N );
	}, /Fourteenth argument/, 'iu = N' );
	assert.throws( function bad() {
		runIndex( N, 2, 1 );
	}, /Fourteenth argument/, 'iu < il' );
	const all = runIndex( N, 0, N - 1 );
	const mid = runIndex( N, 1, 2 );
	assert.strictEqual( all.length, N, 'il = 0, iu = N-1: M' );
	assert.strictEqual( mid.length, 2, 'il = 1, iu = 2: M' );
	assert.ok( Math.abs( mid[ 0 ] - all[ 1 ] ) <= 1e-13 * all[ 1 ], 'il = 1, iu = 2: second eigenvalue' );
	assert.ok( Math.abs( mid[ 1 ] - all[ 2 ] ) <= 1e-13 * all[ 2 ], 'il = 1, iu = 2: third eigenvalue' );
	assert.deepStrictEqual( runIndex( 0, 0, -1 ), [], 'N = 0: il = 0, iu = -1' );
	assert.throws( function bad() {
		runIndex( 0, 0, 0 );
	}, /Fourteenth argument/, 'N = 0: iu = 0' );

	function runIndex( n, il, iu ) {
		const m = new Int32Array( 1 );
		const w = new Float64Array( Math.max( 1, n ) );
		const info = dsygvx( 'column-major', 1, 'no-vectors', 'index', 'lower', n, matrix( n, 2.0 ), Math.max( 1, n ), matrix( n, n ), Math.max( 1, n ), 0.0, 0.0, il, iu, 0.0, m, w, 1, new Float64Array( 1 ), 1, null, null, new Int32Array( Math.max( 1, n ) ), 1 );
		assert.strictEqual( info, 0, 'info' );
		return Array.from( w.subarray( 0, m[ 0 ] ) );
	}
});
