/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgetsqrhrt from './../lib/dgetsqrhrt.js';
import workspace from './../lib/workspace.js';


// TESTS //

test( 'dgetsqrhrt is a function', function t() {
	assert.strictEqual( typeof dgetsqrhrt, 'function', 'is a function' );
});

test( 'dgetsqrhrt has expected arity', function t() {
	assert.strictEqual( dgetsqrhrt.length, 11, 'has expected arity' );
});

test( 'dgetsqrhrt throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'invalid', 2, 2, 3, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 64 ) );
	}, TypeError );
});

test( 'dgetsqrhrt throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', -1, 2, 3, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError for N < 0', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 2, -1, 3, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError when M < N', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 2, 3, 4, 2, 2, new Float64Array( 6 ), 2, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError when mb1 <= N', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 4, 3, 3, 2, 2, new Float64Array( 12 ), 4, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError when nb1 < 1', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 4, 3, 4, 0, 2, new Float64Array( 12 ), 4, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError when nb2 < 1', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 4, 3, 4, 2, 0, new Float64Array( 12 ), 4, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError for too small LDA (column-major)', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 4, 3, 4, 2, 2, new Float64Array( 12 ), 2, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError for too small LDA (row-major)', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'row-major', 4, 3, 4, 2, 2, new Float64Array( 12 ), 2, new Float64Array( 6 ), 3, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError for too small LDT (column-major)', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'column-major', 4, 3, 4, 2, 2, new Float64Array( 12 ), 4, new Float64Array( 6 ), 1, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt throws RangeError for too small LDT (row-major)', function t() {
	assert.throws( function throws() {
		dgetsqrhrt( 'row-major', 4, 3, 4, 2, 2, new Float64Array( 12 ), 3, new Float64Array( 6 ), 2, new Float64Array( 64 ) );
	}, RangeError );
});

test( 'dgetsqrhrt computes a QR factorization on a small matrix (column-major)', function t() {
	const A = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 1.0, 4.0, 2.0, 3.0, 3.0, 2.0, 5.0, 1.0 ] ); // eslint-disable-line max-len
	const T = new Float64Array( 6 );
	const W = new Float64Array( 256 );
	const info = dgetsqrhrt( 'column-major', 4, 3, 4, 2, 2, A, 4, T, 2, W );
	assert.strictEqual( info, 0, 'INFO returned 0' );
});

test( 'dgetsqrhrt computes a QR factorization on a small matrix (row-major)', function t() {
	// Row-major M=4, N=3. Same logical matrix as the column-major test, transposed in memory.
	const A = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 4.0, 2.0, 3.0, 2.0, 5.0, 1.0, 3.0, 1.0 ] ); // eslint-disable-line max-len
	const T = new Float64Array( 6 );
	const W = new Float64Array( 256 );
	const info = dgetsqrhrt( 'row-major', 4, 3, 4, 2, 2, A, 3, T, 3, W );
	assert.strictEqual( info, 0, 'INFO returned 0' );
});

test( 'dgetsqrhrt: the null WORK allocation is the reference optimum MAX( 1, LWORKOPT ), one element at N = 0 (LAPACK 3.12.1)', function t() {
	const A = new Float64Array( 3 );
	const T = new Float64Array( 1 );
	let info;
	assert.strictEqual( workspace( 3, 0, 4, 2, null ).WORK.length, 1, 'N = 0' );
	assert.strictEqual( workspace( 4, 3, 4, 2, null ).WORK.length, 19, 'M = 4, N = 3' ); // LWT = 6, LW1 = 6, LW2 = 4: MAX( 12, 6+9+4, 6+9+3 )
	info = dgetsqrhrt( 'column-major', 3, 0, 4, 2, 2, A, 3, T, 1, null );
	assert.strictEqual( info, 0, 'INFO returned 0' );
});
