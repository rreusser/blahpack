/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgetrf2 from './../lib/strided.js';

// FIXTURES //

import _3x3 from './fixtures/3x3.json' with { type: 'json' };
import _4x3 from './fixtures/4x3.json' with { type: 'json' };
import _3x4 from './fixtures/3x4.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import _1x1 from './fixtures/1x1.json' with { type: 'json' };
import col_vector from './fixtures/col_vector.json' with { type: 'json' };
import row_vector from './fixtures/row_vector.json' with { type: 'json' };
import _4x4 from './fixtures/4x4.json' with { type: 'json' };
import negcone_signed_zero from './fixtures/negcone_signed_zero.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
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
* Converts 1-based Fortran IPIV values to 0-based JS IPIV values.
*/
function ipivTo0Based( ipiv1 ) {
	const out = new Int32Array( ipiv1.length );
	let i;
	for ( i = 0; i < ipiv1.length; i++ ) {
		out[ i ] = ipiv1[ i ] - 1;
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

test( 'zgetrf2: 3x3 non-singular complex matrix', function t() {

	const tc = _3x3;
	const a = new Complex128Array([
		2,
		1,
		4,
		2,
		8,
		3,
		1,
		0.5,
		3,
		1,
		7,
		2,
		1,
		0.1,
		3,
		0.5,
		9,
		1
	]);
	const ipiv = new Int32Array( 3 );
	const info = zgetrf2( 3, 3, a, 1, 3, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	const expectedIPIV = ipivTo0Based( tc.ipiv );
	assert.deepEqual( ipiv, expectedIPIV, 'ipiv' );
});

test( 'zgetrf2: 4x3 tall matrix (M > N)', function t() {

	const tc = _4x3;
	const a = new Complex128Array([
		2,
		1,
		0,
		0.5,
		1,
		0.2,
		0,
		0.1,
		1,
		0.3,
		3,
		1,
		0,
		0.4,
		1,
		0.5,
		0,
		0.1,
		1,
		0.6,
		4,
		2,
		2,
		1
	]);
	const ipiv = new Int32Array( 3 );
	const info = zgetrf2( 4, 3, a, 1, 4, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: 3x4 wide matrix (M < N)', function t() {

	const tc = _3x4;
	const a = new Complex128Array([
		1,
		0.5,
		4,
		1,
		7,
		2,
		2,
		0.3,
		5,
		1.5,
		8,
		2.5,
		3,
		0.1,
		6,
		0.5,
		9,
		3,
		10,
		1,
		11,
		2,
		12,
		3
	]);
	const ipiv = new Int32Array( 3 );
	const info = zgetrf2( 3, 4, a, 1, 3, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: singular matrix (info > 0)', function t() {

	const tc = singular;
	const a = new Complex128Array([
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		0
	]);
	const ipiv = new Int32Array( 3 );
	const info = zgetrf2( 3, 3, a, 1, 3, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info should be 2 (singular at column 2)' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: N=0 quick return', function t() {

	const a = new Complex128Array( [ 99, 99 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 3, 0, a, 1, 3, 0, ipiv, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zgetrf2: M=0 quick return', function t() {

	const a = new Complex128Array( 1 );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 0, 3, a, 1, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zgetrf2: 1x1 non-singular', function t() {

	const tc = _1x1;
	const a = new Complex128Array( [ 5, 3 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 1, 1, a, 1, 1, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: 1x1 singular (zero)', function t() {

	const a = new Complex128Array( [ 0, 0 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 1, 1, a, 1, 1, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assert.equal( view[ 0 ], 0.0, 'a[0] should be 0' );
	assert.equal( view[ 1 ], 0.0, 'a[1] should be 0' );
	assert.equal( info, 1, 'info should be 1' );
	assert.equal( ipiv[ 0 ], 0, 'ipiv[0] should be 0 (0-based)' );
});

test( 'zgetrf2: Nx1 column vector', function t() {

	const tc = col_vector;
	const a = new Complex128Array( [ 1, 0.5, 5, 2, 3, 1 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 3, 1, a, 1, 3, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: 1xN row vector', function t() {

	const tc = row_vector;
	const a = new Complex128Array( [ 2, 1, 3, 0.5, 7, 2 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 1, 3, a, 1, 1, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: 4x4 well-conditioned complex matrix', function t() {

	const tc = _4x4;
	const a = new Complex128Array([
		10,
		1,
		1,
		2,
		2,
		-1,
		3,
		0.5,        // col 0
		1,
		-1,
		12,
		2,
		1,
		3,
		2,
		-0.5,        // col 1
		2,
		0.5,
		3,
		-1,
		15,
		1,
		1,
		2,         // col 2
		1,
		1,
		2,
		0.5,
		3,
		-2,
		20,
		3          // col 3
	]);
	const ipiv = new Int32Array( 4 );
	const info = zgetrf2( 4, 4, a, 1, 4, 0, ipiv, 1, 0 );
	const view = reinterpret( a, 0 );
	assertArrayClose( toArray( view ), tc.a, 1e-13, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});

test( 'zgetrf2: Nx1 column with subnormal pivot (sfmin path)', function t() {

	const a = new Complex128Array( [ 1e-310, 0, 5e-311, 0, 2e-311, 0 ] );
	const ipiv = new Int32Array( 1 );
	const info = zgetrf2( 3, 1, a, 1, 3, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info should be 0' );
	assert.equal( ipiv[ 0 ], 0, 'pivot should be row 0 (largest element)' );
	const view = reinterpret( a, 0 );
	assertClose( view[ 2 ], 5e-311 / 1e-310, 1e-10, 'a[1] real' );
	assertClose( view[ 4 ], 2e-311 / 1e-310, 1e-10, 'a[2] real' );
});

test( 'zgetrf2: LU is exactly equivariant when A is scaled by 2^-600 and 2^600 (ticket 0142)', function t() {
	const scales = [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ];
	const M = 4;
	const N = 3;

	// Column-major, interleaved re/im; both parts nonzero, entries O(1):
	const X = [
		0.7, -0.3, 2.1, 1.3, -1.1, 0.9, 0.4, 1.7,
		1.9, 0.6, -0.8, 1.2, 1.4, -2.3, 0.3, 0.5,
		-1.6, 0.2, 0.9, -0.7, 2.2, 1.1, -0.6, 1.8
	];
	const A0 = new Complex128Array( X );
	const ipiv0 = new Int32Array( N );
	const info0 = zgetrf2( M, N, A0, 1, M, 0, ipiv0, 1, 0 );
	const A0v = reinterpret( A0, 0 );
	let ipiv;
	let info;
	let Av;
	let s;
	let A;
	let i;
	let j;
	let k;
	let p;

	// Every pivot magnitude ~ s is far above sfmin (~2.2e-308), so the scaled run must take the same `|pivot| >= sfmin` branch as the unscaled run; then L (scale-invariant) and U (scales with s) are exact because s is a power of two:
	for ( k = 0; k < scales.length; k++ ) {
		s = scales[ k ];
		A = new Complex128Array( X.map( function scale( v ) {
			return v * s;
		}));
		ipiv = new Int32Array( N );
		info = zgetrf2( M, N, A, 1, M, 0, ipiv, 1, 0 );
		assert.strictEqual( info, info0, 'info' );
		assert.deepStrictEqual( ipiv, ipiv0, 'ipiv' );
		Av = reinterpret( A, 0 );
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				p = 2 * ( i + ( j * M ) );
				if ( i <= j ) {
					// U scales with s:
					assert.strictEqual( Av[ p ], A0v[ p ] * s, 'U re (' + i + ',' + j + ')' ); // eslint-disable-line max-len
					assert.strictEqual( Av[ p + 1 ], A0v[ p + 1 ] * s, 'U im (' + i + ',' + j + ')' ); // eslint-disable-line max-len
				} else {
					// L is scale-invariant:
					assert.strictEqual( Av[ p ], A0v[ p ], 'L re (' + i + ',' + j + ')' ); // eslint-disable-line max-len
					assert.strictEqual( Av[ p + 1 ], A0v[ p + 1 ], 'L im (' + i + ',' + j + ')' ); // eslint-disable-line max-len
				}
			}
		}
	}
});

test( 'zgetrf2: a pivot of modulus exactly sfmin scales by its reciprocal (ZSCAL), not by division, as ABS(A(1,1)) .GE. SFMIN does', function t() { // eslint-disable-line max-len
	// 1/(2^-1022 + 0i) is (2^1022, +0) (Smith's division, as gfortran does).
	// The entry below the pivot must be smaller for the pivot to stay put, so
	// it is the subnormal x = (3*2^-1074, -0). ZSCAL gives x*(2^1022, +0) =
	// (3*2^-52, +0), where dividing element by element gives (3*2^-52, -0). Only the sign of the zero
	// tells the branches apart, so the test compares with Object.is.
	const sfmin = Math.pow( 2, -1022 );
	const A = new Complex128Array( [ sfmin, 0.0, 3.0 * Math.pow( 2, -1074 ), -0.0 ] );
	const IPIV = new Int32Array( 1 );
	const info = zgetrf2( 2, 1, A, 1, 2, 0, IPIV, 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.strictEqual( IPIV[ 0 ], 0, 'IPIV' );
	assert.strictEqual( Av[ 2 ], 3.0 * Math.pow( 2, -52 ), 'L(2,1) real part' );
	assert.ok( Object.is( Av[ 3 ], 0.0 ), 'L(2,1) imaginary part is +0 (the ZSCAL branch): ' + Object.is( Av[ 3 ], -0.0 ) );
});


// NEGATIVE COMPLEX ONE (ticket 0147) //

test( 'zgetrf2: the Schur-complement update uses the reference\'s -ONE, (-1, -0), so a zero product keeps its sign', function t() {
	const tc = negcone_signed_zero;
	const A = new Complex128Array( [ 2.0, 0.0, 0.0, 0.0, 1.0, 0.0, -0.0, -0.0 ] );
	const ipiv = new Int32Array( 2 );
	const info = zgetrf2( 2, 2, A, 1, 2, 0, ipiv, 1, 0 );

	// With alpha = (-1, +0) the updated A(1,1) came out (+0, +0); the reference gives (+0, -0):
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( A, 0 ) ), tc.a, 'a, bit for bit' );
	assert.deepStrictEqual( ipiv, ipivTo0Based( tc.ipiv ), 'ipiv' );
});
