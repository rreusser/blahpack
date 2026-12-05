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
import dgsvj1 from './../lib/dgsvj1.js';


// VARIABLES //

const EPS = 2.220446049250313e-16;
const SFMIN = 2.2250738585072014e-308;
const TOL = 1.0e-10;


// TESTS //

test( 'dgsvj1 is a function', function t() {
	assert.strictEqual( typeof dgsvj1, 'function', 'is a function' );
});

test( 'dgsvj1 has expected arity', function t() {
	assert.strictEqual( dgsvj1.length, 19, 'has expected arity' );
});

test( 'dgsvj1 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgsvj1( 'invalid', 'no-v', 2, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, TypeError );
});

test( 'dgsvj1 throws TypeError for invalid jobv', function t() {
	assert.throws( function throws() {
		dgsvj1( 'column-major', 'invalid', 2, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, TypeError );
});

test( 'dgsvj1 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgsvj1( 'column-major', 'no-v', -1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, RangeError );
});

test( 'dgsvj1 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgsvj1( 'column-major', 'no-v', 2, -1, 1, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, RangeError );
});

test( 'dgsvj1 throws RangeError for LDA < M (column-major)', function t() {
	assert.throws( function throws() {
		dgsvj1( 'column-major', 'no-v', 4, 2, 1, new Float64Array( 8 ), 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgsvj1 throws RangeError for LDA < N (row-major)', function t() {
	assert.throws( function throws() {
		dgsvj1( 'row-major', 'no-v', 2, 4, 1, new Float64Array( 8 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, RangeError );
});

test( 'dgsvj1 throws RangeError for LDV < M (column-major)', function t() {
	assert.throws( function throws() {
		dgsvj1( 'column-major', 'compute-v', 4, 2, 1, new Float64Array( 8 ), 4, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dgsvj1 throws RangeError for LDV < N (row-major)', function t() {
	assert.throws( function throws() {
		dgsvj1( 'row-major', 'compute-v', 2, 4, 1, new Float64Array( 8 ), 4, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, 0, new Float64Array( 8 ), 1, EPS, SFMIN, TOL, 1, new Float64Array( 2 ) );
	}, RangeError );
});

test( 'dgsvj1 column-major with N=1 returns valid info', function t() {
	const a = new Float64Array( [ 3, 4, 0 ] );
	const d = new Float64Array( [ 1 ] );
	const sva = new Float64Array( [ 5 ] );
	const V = new Float64Array( 9 );
	const work = new Float64Array( 3 );
	const info = dgsvj1( 'column-major', 'no-v', 3, 1, 0, a, 3, d, 1, sva, 1, 0, V, 3, EPS, SFMIN, TOL, 2, work );
	assert.equal( typeof info, 'number', 'returns a number' );
});
