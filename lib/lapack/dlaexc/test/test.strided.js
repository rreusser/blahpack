/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaexc from './../lib/strided.js';
import base from './../lib/base.js';

// FIXTURES //

import n1_1_n2_1_wantq_true from './fixtures/n1_1_n2_1_wantq_true.json' with { type: 'json' };
import n1_1_n2_1_wantq_false from './fixtures/n1_1_n2_1_wantq_false.json' with { type: 'json' };
import n1_1_n2_2_wantq_true from './fixtures/n1_1_n2_2_wantq_true.json' with { type: 'json' };
import n1_1_n2_2_wantq_false from './fixtures/n1_1_n2_2_wantq_false.json' with { type: 'json' };
import n1_2_n2_1_wantq_true from './fixtures/n1_2_n2_1_wantq_true.json' with { type: 'json' };
import n1_2_n2_1_wantq_false from './fixtures/n1_2_n2_1_wantq_false.json' with { type: 'json' };
import n1_2_n2_2_wantq_true from './fixtures/n1_2_n2_2_wantq_true.json' with { type: 'json' };
import n1_2_n2_2_wantq_false from './fixtures/n1_2_n2_2_wantq_false.json' with { type: 'json' };
import n1_1_n2_1_boundary from './fixtures/n1_1_n2_1_boundary.json' with { type: 'json' };
import n1_1_n2_1_start from './fixtures/n1_1_n2_1_start.json' with { type: 'json' };
import swap_rejected_n1_2_n2_2 from './fixtures/swap_rejected_n1_2_n2_2.json' with { type: 'json' };
import thresh_tie_n1_1_n2_2 from './fixtures/thresh_tie_n1_1_n2_2.json' with { type: 'json' };
import thresh_tie_n1_2_n2_1 from './fixtures/thresh_tie_n1_2_n2_1.json' with { type: 'json' };
import thresh_tie_n1_2_n2_2 from './fixtures/thresh_tie_n1_2_n2_2.json' with { type: 'json' };
import interior_n1_1_n2_1 from './fixtures/interior_n1_1_n2_1.json' with { type: 'json' };
import interior_n1_1_n2_2 from './fixtures/interior_n1_1_n2_2.json' with { type: 'json' };
import interior_n1_2_n2_1 from './fixtures/interior_n1_2_n2_1.json' with { type: 'json' };
import interior_n1_2_n2_2 from './fixtures/interior_n1_2_n2_2.json' with { type: 'json' };
import interior_n1_2_n2_2_b1 from './fixtures/interior_n1_2_n2_2_b1.json' with { type: 'json' };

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
* Build an NxN column-major matrix and identity Q for dlaexc tests.
*/
function buildSchurMatrix( entries, N ) {
	const T = new Float64Array( N * N );
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		T[ entries[ i ][ 0 ] + entries[ i ][ 1 ] * N ] = entries[ i ][ 2 ];
	}
	return T;
}

/**
* Eye.
*
* @private
* @param {*} N - N
* @returns {*} result
*/
function eye( N ) {
	const Q = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Q[ i + i * N ] = 1.0;
	}
	return Q;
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

/**
* Runs dlaexc at `j1 = 0` (0-based) on `T = sc * TV` (column-major) with `Q = I` and checks INFO, T and Q against a reference fixture.
*
* @private
* @param {Object} tc - fixture
* @param {NonNegativeInteger} N - order
* @param {Array} TV - column-major entries of T before scaling
* @param {number} sc - scale factor
* @param {integer} n1 - order of the first block
* @param {integer} n2 - order of the second block
*/
function checkSwapCase( tc, N, TV, sc, n1, n2 ) {
	const WORK = new Float64Array( N );
	const T = new Float64Array( N * N );
	const Q = eye( N );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		T[ i ] = sc * TV[ i ];
	}
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 0, n1, n2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
}

/**
* Runs dlaexc at `j1` on an `N`-by-`(N+1)` column-major buffer (column `N+1` holds sentinels) and checks INFO, T and Q against a reference fixture.
*
* T is upper quasi-triangular with `T(i,i) = i` and `T(i,j) = 0.1 i + 0.05 j` above the diagonal, except for a 2-by-2 block (`a = d = k + 0.5`, `b`, `c`) at 1-based row `k = j1 + 1` when `n1 = 2` and `k = j1 + n1 + 1` when `n2 = 2` (`j1` 0-based). `Q(i,j) = 1/(i+j-1) + [i=j]`. An entry the reference gives as zero must be exactly zero.
*
* @private
* @param {Object} tc - fixture
* @param {NonNegativeInteger} N - order
* @param {integer} j1 - first row of the first block (0-based)
* @param {integer} n1 - order of the first block
* @param {integer} n2 - order of the second block
* @param {number} b - superdiagonal of each 2-by-2 block
* @param {number} c - subdiagonal of each 2-by-2 block
*/
function checkInteriorCase( tc, N, j1, n1, n2, b, c ) {
	const WORK = new Float64Array( N );
	const T = new Float64Array( N * ( N + 1 ) );
	const Q = new Float64Array( N * ( N + 1 ) );
	let info;
	let i;
	let j;
	let k;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i < j; i++ ) {
			T[ ( i - 1 ) + ( ( j - 1 ) * N ) ] = ( 0.1 * i ) + ( 0.05 * j );
		}
		T[ ( j - 1 ) + ( ( j - 1 ) * N ) ] = j;
		for ( i = 1; i <= N; i++ ) {
			Q[ ( i - 1 ) + ( ( j - 1 ) * N ) ] = 1.0 / ( i + j - 1 );
		}
		Q[ ( j - 1 ) + ( ( j - 1 ) * N ) ] += 1.0;
	}
	for ( i = 1; i <= N; i++ ) {
		T[ ( i - 1 ) + ( N * N ) ] = 10.0 + i;
		Q[ ( i - 1 ) + ( N * N ) ] = 20.0 + i;
	}
	for ( k = 0; k < 2; k++ ) {
		if ( ( k === 0 && n1 === 2 ) || ( k === 1 && n2 === 2 ) ) {
			i = ( k === 0 ) ? j1 : j1 + n1;
			T[ i + ( i * N ) ] = i + 1.5;
			T[ ( i + 1 ) + ( ( i + 1 ) * N ) ] = i + 1.5;
			T[ i + ( ( i + 1 ) * N ) ] = b;
			T[ ( i + 1 ) + ( i * N ) ] = c;
		}
	}
	info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, j1, n1, n2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-14, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-14, 'Q' );
	for ( i = 0; i < tc.T.length; i++ ) {
		if ( tc.T[ i ] === 0.0 ) {
			assert.strictEqual( T[ i ], 0.0, 'T[' + i + '] is exactly zero' );
		}
	}
}


// TESTS //

test( 'dlaexc: N1=1, N2=1, WANTQ=true', function t() {

	const tc = n1_1_n2_1_wantq_true;
	const N = 4;
	const T = buildSchurMatrix([
		[0, 0, 4],
		[0, 1, 1],
		[0, 2, 0.5],
		[0, 3, 0.2],
		[1, 1, 3],
		[1, 2, 0.8],
		[1, 3, 0.3],
		[2, 2, 2],
		[2, 3, 0.6],
		[3, 3, 1]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 1, 1, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=1, N2=1, WANTQ=false', function t() {

	const tc = n1_1_n2_1_wantq_false;
	const N = 4;
	const T = buildSchurMatrix([
		[0, 0, 4],
		[0, 1, 1],
		[0, 2, 0.5],
		[0, 3, 0.2],
		[1, 1, 3],
		[1, 2, 0.8],
		[1, 3, 0.3],
		[2, 2, 2],
		[2, 3, 0.6],
		[3, 3, 1]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( false, N, T, 1, N, 0, Q, 1, N, 0, 1, 1, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q unchanged' );
});

test( 'dlaexc: N1=1, N2=2, WANTQ=true', function t() {

	const tc = n1_1_n2_2_wantq_true;
	const N = 5;
	const T = buildSchurMatrix([
		[0, 0, 5],
		[0, 1, 1],
		[0, 2, 0.3],
		[0, 3, 0.2],
		[0, 4, 0.1],
		[1, 1, 3],
		[1, 2, 2],
		[1, 3, 0.5],
		[1, 4, 0.4],
		[2, 1, -2],
		[2, 2, 3],
		[2, 3, 0.7],
		[2, 4, 0.6],
		[3, 3, 1],
		[3, 4, 0.9],
		[4, 4, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 0, 1, 2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=1, N2=2, WANTQ=false', function t() {

	const tc = n1_1_n2_2_wantq_false;
	const N = 5;
	const T = buildSchurMatrix([
		[0, 0, 5],
		[0, 1, 1],
		[0, 2, 0.3],
		[0, 3, 0.2],
		[0, 4, 0.1],
		[1, 1, 3],
		[1, 2, 2],
		[1, 3, 0.5],
		[1, 4, 0.4],
		[2, 1, -2],
		[2, 2, 3],
		[2, 3, 0.7],
		[2, 4, 0.6],
		[3, 3, 1],
		[3, 4, 0.9],
		[4, 4, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( false, N, T, 1, N, 0, Q, 1, N, 0, 0, 1, 2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
});

test( 'dlaexc: N1=2, N2=1, WANTQ=true', function t() {

	const tc = n1_2_n2_1_wantq_true;
	const N = 5;
	const T = buildSchurMatrix([
		[0, 0, 3],
		[0, 1, 2],
		[0, 2, 0.5],
		[0, 3, 0.2],
		[0, 4, 0.1],
		[1, 0, -2],
		[1, 1, 3],
		[1, 2, 0.8],
		[1, 3, 0.3],
		[1, 4, 0.15],
		[2, 2, 5],
		[2, 3, 0.6],
		[2, 4, 0.4],
		[3, 3, 1],
		[3, 4, 0.9],
		[4, 4, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 0, 2, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=2, N2=1, WANTQ=false', function t() {

	const tc = n1_2_n2_1_wantq_false;
	const N = 5;
	const T = buildSchurMatrix([
		[0, 0, 3],
		[0, 1, 2],
		[0, 2, 0.5],
		[0, 3, 0.2],
		[0, 4, 0.1],
		[1, 0, -2],
		[1, 1, 3],
		[1, 2, 0.8],
		[1, 3, 0.3],
		[1, 4, 0.15],
		[2, 2, 5],
		[2, 3, 0.6],
		[2, 4, 0.4],
		[3, 3, 1],
		[3, 4, 0.9],
		[4, 4, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( false, N, T, 1, N, 0, Q, 1, N, 0, 0, 2, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
});

test( 'dlaexc: N1=2, N2=2, WANTQ=true', function t() {

	const tc = n1_2_n2_2_wantq_true;
	const N = 6;
	const T = buildSchurMatrix([
		[0, 0, 4],
		[0, 1, 1],
		[0, 2, 0.5],
		[0, 3, 0.3],
		[0, 4, 0.2],
		[0, 5, 0.1],
		[1, 0, -1],
		[1, 1, 4],
		[1, 2, 0.8],
		[1, 3, 0.4],
		[1, 4, 0.25],
		[1, 5, 0.15],
		[2, 2, 2],
		[2, 3, 3],
		[2, 4, 0.6],
		[2, 5, 0.35],
		[3, 2, -3],
		[3, 3, 2],
		[3, 4, 0.7],
		[3, 5, 0.45],
		[4, 4, 1],
		[4, 5, 0.9],
		[5, 5, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 0, 2, 2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=2, N2=2, WANTQ=false', function t() {

	const tc = n1_2_n2_2_wantq_false;
	const N = 6;
	const T = buildSchurMatrix([
		[0, 0, 4],
		[0, 1, 1],
		[0, 2, 0.5],
		[0, 3, 0.3],
		[0, 4, 0.2],
		[0, 5, 0.1],
		[1, 0, -1],
		[1, 1, 4],
		[1, 2, 0.8],
		[1, 3, 0.4],
		[1, 4, 0.25],
		[1, 5, 0.15],
		[2, 2, 2],
		[2, 3, 3],
		[2, 4, 0.6],
		[2, 5, 0.35],
		[3, 2, -3],
		[3, 3, 2],
		[3, 4, 0.7],
		[3, 5, 0.45],
		[4, 4, 1],
		[4, 5, 0.9],
		[5, 5, 0.5]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( false, N, T, 1, N, 0, Q, 1, N, 0, 0, 2, 2, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
});

test( 'dlaexc: quick return N=0', function t() {
	const info = dlaexc( true, 0, new Float64Array(0), 1, 0, 0, new Float64Array(0), 1, 0, 0, 0, 1, 1, new Float64Array(0), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'info' );
});

test( 'dlaexc: quick return n1=0', function t() {

	const T = new Float64Array( 16 );
	const Q = new Float64Array( 16 );
	const WORK = new Float64Array( 4 );
	const info = dlaexc( true, 4, T, 1, 4, 0, Q, 1, 4, 0, 0, 0, 1, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'dlaexc: N1=1, N2=1 boundary (end of matrix)', function t() {

	const tc = n1_1_n2_1_boundary;
	const N = 3;
	const T = buildSchurMatrix([
		[0, 0, 5],
		[0, 1, 1],
		[0, 2, 0.5],
		[1, 1, 3],
		[1, 2, 0.8],
		[2, 2, 1]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 1, 1, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=1, N2=1 at start (j1=0)', function t() {

	const tc = n1_1_n2_1_start;
	const N = 3;
	const T = buildSchurMatrix([
		[0, 0, 5],
		[0, 1, 1],
		[0, 2, 0.5],
		[1, 1, 3],
		[1, 2, 0.8],
		[2, 2, 1]
	], N);
	const Q = eye( N );
	const WORK = new Float64Array( N );
	const info = dlaexc( true, N, T, 1, N, 0, Q, 1, N, 0, 0, 1, 1, WORK, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toArray( T ), tc.T, 1e-12, 'T' );
	assertArrayClose( toArray( Q ), tc.Q, 1e-12, 'Q' );
});

test( 'dlaexc: N1=2, N2=2 swap rejected (INFO = 1)', function t() {
	checkSwapCase( swap_rejected_n1_2_n2_2, 4, [ 1.0, 2.0, 0.0, 0.0, -1.0, -2.0, 0.0, 0.0, 1.0, 4.0, -1.0, 0.0, 2.0, -1.0, -2.0, -1.0 ], 1.0, 2, 2 ); // eslint-disable-line max-len
});

test( 'dlaexc: N1=1, N2=2 residual equal to THRESH = SMLNUM accepts the swap', function t() {
	checkSwapCase( thresh_tie_n1_1_n2_2, 3, [ 4.0, 0.0, 0.0, -3.0, 0.0, -3.0, -4.0, -4.0, 2.0 ], Math.pow( 2.0, -970 ), 1, 2 ); // eslint-disable-line max-len
});

test( 'dlaexc: N1=2, N2=1 residual equal to THRESH = SMLNUM accepts the swap', function t() {
	checkSwapCase( thresh_tie_n1_2_n2_1, 3, [ -4.0, -3.0, 0.0, 0.0, -1.0, 0.0, 0.0, 2.0, 1.0 ], Math.pow( 2.0, -971 ), 2, 1 ); // eslint-disable-line max-len
});

test( 'dlaexc: N1=2, N2=2 residual equal to THRESH accepts the swap', function t() {
	checkSwapCase( thresh_tie_n1_2_n2_2, 4, [ -4.0, -3.0, 0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0, 1.0, -3.0, 1.0, -1.0, 2.0, -2.0, 2.0 ], 1.0, 2, 2 ); // eslint-disable-line max-len
});

test( 'dlaexc: N1=1, N2=1 at j1=2 of N=7 (rows and columns on both sides, general Q)', function t() {
	checkInteriorCase( interior_n1_1_n2_1, 7, 2, 1, 1, 1.5, -0.75 );
});

test( 'dlaexc: N1=1, N2=2 at j1=2 of N=7 (rows and columns on both sides, general Q)', function t() {
	checkInteriorCase( interior_n1_1_n2_2, 7, 2, 1, 2, 1.5, -0.75 );
});

test( 'dlaexc: N1=2, N2=1 at j1=2 of N=7 (rows and columns on both sides, general Q)', function t() {
	checkInteriorCase( interior_n1_2_n2_1, 7, 2, 2, 1, 1.5, -0.75 );
});

test( 'dlaexc: N1=2, N2=2 at j1=2 of N=7 (rows and columns on both sides, general Q)', function t() {
	checkInteriorCase( interior_n1_2_n2_2, 7, 2, 2, 2, 1.5, -0.75 );
});

test( 'dlaexc: N1=2, N2=2 at j1=2 of N=7, b = 1, c = -1 (the zeroed 1-based T(j1+3:j1+4, j1+2) round to nonzero)', function t() {
	checkInteriorCase( interior_n1_2_n2_2_b1, 7, 2, 2, 2, 1.0, -1.0 );
});

test( 'base: the Sylvester solution X starts from zeros on every call (an element dlasy2 leaves unwritten reads 0, not the previous call\'s value)', function t() {
	var r1;
	var r2;

	// Out-of-contract n2 = 3: dlaexc takes its N1=2, N2=1 branch (reads X(1,1) and X(2,1)), while dlasy2 solves as N1=1 and writes only X(1,1) and X(1,2). T(4,4) = Infinity makes the threshold infinite so the swap is applied...
	function prime( b ) {
		// A valid N1=2, N2=2 swap: dlasy2 writes all four elements of X...
		var T = new Float64Array( [ 1.0, -b, 0.0, 0.0, 2.0, 1.0, 0.0, 0.0, 3.0, 4.0, 5.0, -1.0, 6.0, 7.0, 2.0, 5.0 ] );
		base( false, 4, T, 1, 4, 0, new Float64Array( 16 ), 1, 4, 0, 1, 2, 2, new Float64Array( 4 ), 1, 0 );
	}
	function run() {
		var info;
		var T = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 2.0, 3.0, 0.0, 0.0, 4.0, 5.0, 6.0, 0.0, 7.0, 8.0, 9.0, Infinity ] );
		var Q = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 ] );
		info = base( true, 4, T, 1, 4, 0, Q, 1, 4, 0, 1, 1, 3, new Float64Array( 4 ), 1, 0 );
		return {
			'info': info,
			'T': T,
			'Q': Q
		};
	}
	prime( 3.0 );
	r1 = run();
	prime( 0.5 );
	r2 = run();
	assert.strictEqual( r1.info, 0, 'swap applied' );
	assert.deepStrictEqual( r2, r1, 'independent of the previous call' );

	// X(2,1) = 0, so the reflector's second component is zero and Q(2,1) = Q(1,2) = 0 exactly...
	assert.strictEqual( r1.Q[ 1 ], 0.0, 'Q(2,1)' );
	assert.strictEqual( r1.Q[ 4 ], 0.0, 'Q(1,2)' );
});
