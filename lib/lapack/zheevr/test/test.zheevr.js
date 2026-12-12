/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zheevr from './../lib/zheevr.js';
import base, { computeOptimalWorkSize } from './../lib/base.js';


// TESTS //

test( 'zheevr is a function', function t() {
	assert.strictEqual( typeof zheevr, 'function', 'is a function' );
});

test( 'zheevr has expected arity', function t() {
	assert.strictEqual( zheevr.length, 22, 'has expected arity' );
});

test( 'zheevr throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		zheevr( 'column-major', 2, 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zheevr throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		zheevr( 'column-major', 'no-vectors', 'all', 'upper', -1, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});


/**
* Returns an N-by-N column-major Hermitian matrix.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {number} shift - diagonal shift
* @returns {Complex128Array} matrix
*/
function matrix( N, shift ) {
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			v[ 2 * ( i + ( j * N ) ) ] = ( 1.0 / ( 1 + Math.abs( i - j ) ) ) + ( ( i === j ) ? shift + ( 0.1 * i ) : 0.0 );
			v[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = 0.1 * ( i - j ) / ( 1 + Math.abs( i - j ) );
		}
	}
	return A;
}

/**
* Runs the routine at the given order with the given workspace.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {(Complex128Array|null)} WORK - workspace
* @returns {Object} outputs
*/
function run( N, WORK ) {
	const A = matrix( N, 2.0 );
	const w = new Float64Array( N );
	const Z = new Complex128Array( N * N );
	const m = new Int32Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const info = zheevr( 'column-major', 'compute-vectors', 'all', 'lower', N, A, N, 0.0, 0.0, 0, 0, 0.0, m, w, 1, Z, N, ISUPPZ, 1, WORK, null, null );
	return {
		'info': info,
		'w': w,
		'vectors': reinterpret( Z, 0 )
	};
}

test( 'zheevr: computeOptimalWorkSize returns the reference LWKOPT (max( (NB+1)*N, 2*N ), NB = 32 from ILAENV)', function t() {
	assert.strictEqual( computeOptimalWorkSize( 'lower', 0 ), 1, 'lower, 0' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 1 ), 33, 'lower, 1' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 10 ), 330, 'lower, 10' );
	assert.strictEqual( computeOptimalWorkSize( 'lower', 40 ), 1320, 'lower, 40' );
	assert.strictEqual( computeOptimalWorkSize( 'upper', 40 ), 1320, 'upper, 40' );
});

test( 'zheevr: a null WORK allocates the reference LWKOPT, so the result is bit-identical to a caller-supplied LWKOPT workspace (N = 40, past the DSYTRD/ZHETRD crossover)', function t() {
	const N = 40;
	const expected = run( N, new Complex128Array( ( 32 + 1 ) * N ) );
	const actual = run( N, null );
	assert.strictEqual( actual.info, 0, 'info' );
	assert.strictEqual( expected.info, 0, 'expected info' );
	assert.deepStrictEqual( actual.w, expected.w, 'eigenvalues' );
	assert.deepStrictEqual( actual.vectors, expected.vectors, 'eigenvectors' );
});

test( 'zheevr: range "index" with il = 0 and iu = N-1 (0-based) takes the reference\'s all-eigenvalues path (dsterf), bit-identical to range "all"', function t() {
	const N = 12;
	const results = [];
	let info;
	let k;
	for ( k = 0; k < 2; k++ ) {
		const A = matrix( N, 2.0 );
		const w = new Float64Array( N );
		const m = new Int32Array( 1 );
		info = zheevr( 'column-major', 'no-vectors', ( k === 0 ) ? 'all' : 'index', 'upper', N, A, N, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, new Complex128Array( N ), N, new Int32Array( 2 * N ), 1, null, null, null );
		assert.strictEqual( info, 0, 'info' );
		assert.strictEqual( m[ 0 ], N, 'M' );
		results.push( w );
	}
	assert.deepStrictEqual( results[ 1 ], results[ 0 ], 'eigenvalues' );
});

test( 'zheevr: a negative ISUPPZ stride with range "all" writes the 2*M support entries (ISUPPZ has 2*N elements, N = 1)', function t() {
	const expected = {
		'A': new Complex128Array( [ 3.0, 0.0 ] ),
		'w': new Float64Array( 1 ),
		'Z': new Complex128Array( 1 ),
		'm': new Int32Array( 1 ),
		'ISUPPZ': new Int32Array( [ -7, -7 ] )
	};
	const actual = {
		'A': new Complex128Array( [ 3.0, 0.0 ] ),
		'w': new Float64Array( 1 ),
		'Z': new Complex128Array( 1 ),
		'm': new Int32Array( 1 ),
		'ISUPPZ': new Int32Array( [ -7, -7 ] )
	};
	const einfo = base( 'compute-vectors', 'all', 'lower', 1, expected.A, 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, expected.m, expected.w, 1, 0, expected.Z, 1, 1, 0, expected.ISUPPZ, 1, 0, new Complex128Array( 33 ), 1, 0, new Float64Array( 24 ), 1, 0, new Int32Array( 10 ), 1, 0 ); // eslint-disable-line max-len
	const info = zheevr( 'column-major', 'compute-vectors', 'all', 'lower', 1, actual.A, 1, 0.0, 0.0, 0, 0, 0.0, actual.m, actual.w, 1, actual.Z, 1, actual.ISUPPZ, -1, null, null, null );
	assert.strictEqual( info, einfo, 'info' );
	assert.deepStrictEqual( actual.m, expected.m, 'M' );
	assert.deepStrictEqual( actual.w, expected.w, 'eigenvalues' );
	assert.deepStrictEqual( reinterpret( actual.Z, 0 ), reinterpret( expected.Z, 0 ), 'eigenvectors' );
	assert.deepStrictEqual( Array.from( actual.ISUPPZ ).reverse(), Array.from( expected.ISUPPZ ), 'ISUPPZ (reversed)' );
	assert.deepStrictEqual( Array.from( expected.ISUPPZ ), [ 0, 0 ], 'ISUPPZ written' );
});
