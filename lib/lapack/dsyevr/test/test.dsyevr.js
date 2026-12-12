/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyevr from './../lib/dsyevr.js';
import base, { computeOptimalWorkSize } from './../lib/base.js';


// TESTS //

test( 'dsyevr is a function', function t() {
	assert.strictEqual( typeof dsyevr, 'function', 'is a function' );
});

test( 'dsyevr has expected arity', function t() {
	assert.strictEqual( dsyevr.length, 21, 'has expected arity' );
});

test( 'dsyevr throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dsyevr( 'column-major', 2, 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dsyevr throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dsyevr( 'column-major', 'no-vectors', 'all', 'upper', -1, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});


/**
* Returns an N-by-N column-major symmetric matrix.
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
	const Z = new Float64Array( N * N );
	const m = new Int32Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const info = dsyevr( 'column-major', 'compute-vectors', 'all', 'lower', N, A, N, 0.0, 0.0, 0, 0, 0.0, m, w, 1, Z, N, ISUPPZ, 1, WORK, null );
	return {
		'info': info,
		'w': w,
		'vectors': Z
	};
}

test( 'dsyevr: computeOptimalWorkSize returns the reference LWKOPT (max( (NB+1)*N, 26*N ), NB = 32 from ILAENV)', function t() {
	assert.strictEqual( computeOptimalWorkSize( 'lower', 0 ), 1, 'lower, 0' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 1 ), 33, 'lower, 1' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 10 ), 330, 'lower, 10' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 40 ), 1320, 'lower, 40' );
	assert.strictEqual( computeOptimalWorkSize( 'upper', 40 ), 1320, 'upper, 40' );
});

test( 'dsyevr: a null WORK allocates the reference LWKOPT, so the result is bit-identical to a caller-supplied LWKOPT workspace (N = 40, past the DSYTRD/ZHETRD crossover)', function t() {
	const N = 40;
	const expected = run( N, new Float64Array( ( 32 + 1 ) * N ) );
	const actual = run( N, null );
	assert.strictEqual( actual.info, 0, 'info' );
	assert.strictEqual( expected.info, 0, 'expected info' );
	assert.deepStrictEqual( actual.w, expected.w, 'eigenvalues' );
	assert.deepStrictEqual( actual.vectors, expected.vectors, 'eigenvectors' );
});

test( 'dsyevr: range "index" with il = 0 and iu = N-1 (0-based) takes the reference\'s all-eigenvalues path (dsterf), bit-identical to range "all"', function t() {
	const N = 12;
	const results = [];
	let info;
	let k;
	for ( k = 0; k < 2; k++ ) {
		const A = matrix( N, 2.0 );
		const w = new Float64Array( N );
		const m = new Int32Array( 1 );
		info = dsyevr( 'column-major', 'no-vectors', ( k === 0 ) ? 'all' : 'index', 'upper', N, A, N, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, new Float64Array( N ), N, new Int32Array( 2 * N ), 1, null, null );
		assert.strictEqual( info, 0, 'info' );
		assert.strictEqual( m[ 0 ], N, 'M' );
		results.push( w );
	}
	assert.deepStrictEqual( results[ 1 ], results[ 0 ], 'eigenvalues' );
});

test( 'dsyevr: a negative ISUPPZ stride with range "all" writes the 2*M support entries (ISUPPZ has 2*N elements, N = 1)', function t() {
	const expected = {
		'A': new Float64Array( [ 3.0 ] ),
		'w': new Float64Array( 1 ),
		'Z': new Float64Array( 1 ),
		'm': new Int32Array( 1 ),
		'ISUPPZ': new Int32Array( [ -7, -7 ] )
	};
	const actual = {
		'A': new Float64Array( [ 3.0 ] ),
		'w': new Float64Array( 1 ),
		'Z': new Float64Array( 1 ),
		'm': new Int32Array( 1 ),
		'ISUPPZ': new Int32Array( [ -7, -7 ] )
	};
	const einfo = base( 'compute-vectors', 'all', 'lower', 1, expected.A, 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, expected.m, expected.w, 1, 0, expected.Z, 1, 1, 0, expected.ISUPPZ, 1, 0, new Float64Array( 33 ), 1, 0, new Int32Array( 10 ), 1, 0 ); // eslint-disable-line max-len
	const info = dsyevr( 'column-major', 'compute-vectors', 'all', 'lower', 1, actual.A, 1, 0.0, 0.0, 0, 0, 0.0, actual.m, actual.w, 1, actual.Z, 1, actual.ISUPPZ, -1, null, null );
	assert.strictEqual( info, einfo, 'info' );
	assert.deepStrictEqual( actual.m, expected.m, 'M' );
	assert.deepStrictEqual( actual.w, expected.w, 'eigenvalues' );
	assert.deepStrictEqual( actual.Z, expected.Z, 'eigenvectors' );
	assert.deepStrictEqual( Array.from( actual.ISUPPZ ).reverse(), Array.from( expected.ISUPPZ ), 'ISUPPZ (reversed)' );
	assert.deepStrictEqual( Array.from( expected.ISUPPZ ), [ 0, 0 ], 'ISUPPZ written' );
});

test( 'dsyevr: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
	const N = 4;
	assert.throws( function bad() {
		runIndex( N, -1, 2 );
	}, /Tenth argument/, 'il = -1' );
	assert.throws( function bad() {
		runIndex( N, N, N );
	}, /Tenth argument/, 'il = N' );
	assert.throws( function bad() {
		runIndex( N, 0, N );
	}, /Eleventh argument/, 'iu = N' );
	assert.throws( function bad() {
		runIndex( N, 2, 1 );
	}, /Eleventh argument/, 'iu < il' );
	const all = runIndex( N, 0, N - 1 );
	const mid = runIndex( N, 1, 2 );
	assert.strictEqual( all.length, N, 'il = 0, iu = N-1: M' );
	assert.strictEqual( mid.length, 2, 'il = 1, iu = 2: M' );
	assert.ok( Math.abs( mid[ 0 ] - all[ 1 ] ) <= 1e-14 * all[ 1 ], 'il = 1, iu = 2: second eigenvalue' );
	assert.ok( Math.abs( mid[ 1 ] - all[ 2 ] ) <= 1e-14 * all[ 2 ], 'il = 1, iu = 2: third eigenvalue' );
	assert.deepStrictEqual( runIndex( 0, 0, -1 ), [], 'N = 0: il = 0, iu = -1' );
	assert.throws( function bad() {
		runIndex( 0, 0, 0 );
	}, /Eleventh argument/, 'N = 0: iu = 0' );

	function runIndex( n, il, iu ) {
		const m = new Int32Array( 1 );
		const w = new Float64Array( Math.max( 1, n ) );
		const info = dsyevr( 'column-major', 'no-vectors', 'index', 'lower', n, matrix( n, 2.0 ), Math.max( 1, n ), 0.0, 0.0, il, iu, 0.0, m, w, 1, new Float64Array( 1 ), 1, new Int32Array( 2 * Math.max( 1, n ) ), 1, null, null );
		assert.strictEqual( info, 0, 'info' );
		return Array.from( w.subarray( 0, m[ 0 ] ) );
	}
});
