/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtrsen from './../lib/strided.js';

// FIXTURES //

import all_selected_2x2 from './fixtures/all_selected_2x2.json' with { type: 'json' };
import none_selected from './fixtures/none_selected.json' with { type: 'json' };
import e_compute_s from './fixtures/e_compute_s.json' with { type: 'json' };
import v_compute_sep from './fixtures/v_compute_sep.json' with { type: 'json' };
import b_compute_both from './fixtures/b_compute_both.json' with { type: 'json' };
import n_0 from './fixtures/n_0.json' with { type: 'json' };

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
* Convert column-major Fortran fixture array (4x4 with padding) to column-major Float64Array for N-by-N.
*/
function fromFortranColMajor( arr, N, LDA ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out[ i + j * N ] = arr[ i + j * LDA ];
		}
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

test( 'dtrsen: N V select scalar swap', function t() {

	const N = 3;
	const T = new Float64Array([
		1.0,
		0.0,
		0.0,
		2.0,
		3.0,
		0.0,
		0.5,
		1.0,
		5.0
	]);
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 4 ] = 1;
	Q[ 8 ] = 1;
	const SELECT = new Uint8Array([ 0, 1, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'none', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( M[ 0 ], 1 );
	assertClose( WR[ 0 ], 3.0, 1e-13, 'WR[0]' );
	assertClose( WR[ 1 ], 1.0, 1e-13, 'WR[1]' );
	assertClose( WR[ 2 ], 5.0, 1e-13, 'WR[2]' );
});

test( 'dtrsen: all selected 2x2', function t() {

	const tc = all_selected_2x2;
	const N = 2;
	const T = fromFortranColMajor([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		3.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0
	], N, 4 );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 3 ] = 1;
	const SELECT = new Uint8Array([ 1, 1 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'none', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
	assertArrayClose( toArray( WR ), tc.WR.slice( 0, N ), 1e-13, 'WR' );
	assertArrayClose( toArray( WI ), tc.WI.slice( 0, N ), 1e-13, 'WI' );
});

test( 'dtrsen: none selected', function t() {

	const tc = none_selected;
	const N = 2;
	const T = new Float64Array([ 1.0, 0.0, 2.0, 3.0 ]);
	const Q = new Float64Array([ 1.0, 0.0, 0.0, 1.0 ]);
	const SELECT = new Uint8Array([ 0, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'none', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
});

test( 'dtrsen: E compute S', function t() {

	const tc = e_compute_s;
	const N = 3;
	const T = fromFortranColMajor([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		3.0,
		0.0,
		0.0,
		0.5,
		1.0,
		5.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0
	], N, 4 );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 4 ] = 1;
	Q[ 8 ] = 1;
	const SELECT = new Uint8Array([ 1, 0, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'eigenvalues', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
	assertClose( s[ 0 ], tc.S, 1e-13, 'S' );
});

test( 'dtrsen: V compute SEP', function t() {

	const tc = v_compute_sep;
	const N = 3;
	const T = fromFortranColMajor([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		3.0,
		0.0,
		0.0,
		0.5,
		1.0,
		5.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0
	], N, 4 );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 4 ] = 1;
	Q[ 8 ] = 1;
	const SELECT = new Uint8Array([ 1, 0, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'subspace', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
	assertClose( sep[ 0 ], tc.SEP, 1e-13, 'SEP' );
});

test( 'dtrsen: B compute both', function t() {

	const tc = b_compute_both;
	const N = 3;
	const T = fromFortranColMajor([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		3.0,
		0.0,
		0.0,
		0.5,
		1.0,
		5.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0
	], N, 4 );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 4 ] = 1;
	Q[ 8 ] = 1;
	const SELECT = new Uint8Array([ 1, 0, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'both', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
	assertClose( s[ 0 ], tc.S, 1e-13, 'S' );
	assertClose( sep[ 0 ], tc.SEP, 1e-13, 'SEP' );
});

test( 'dtrsen: N=0', function t() {

	const tc = n_0;
	const T = new Float64Array( 0 );
	const Q = new Float64Array( 0 );
	const SELECT = new Uint8Array( 0 );
	const WR = new Float64Array( 0 );
	const WI = new Float64Array( 0 );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'none', 'update', SELECT, 1, 0, 0, T, 1, 0, 0, Q, 1, 0, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( M[ 0 ], tc.M );
});

test( 'dtrsen: select complex pair (already in leading position)', function t() { // eslint-disable-line max-len

	const N = 4;
	const T = fromFortranColMajor([
		4.0,
		-1.5,
		0.0,
		0.0,
		1.5,
		4.0,
		0.0,
		0.0,
		0.3,
		0.4,
		1.0,
		0.0,
		0.2,
		0.1,
		0.5,
		2.0
	], N, N );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1;
	Q[ 5 ] = 1;
	Q[ 10 ] = 1;
	Q[ 15 ] = 1;
	const SELECT = new Uint8Array([ 1, 1, 0, 0 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const info = dtrsen( 'none', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( M[ 0 ], 2 );
	assertClose( WR[ 0 ], 4.0, 1e-13, 'WR[0]' );
	assertClose( WR[ 1 ], 4.0, 1e-13, 'WR[1]' );
	assertClose( Math.abs( WI[ 0 ] ), 1.5, 1e-13, 'WI[0]' );
	assertClose( Math.abs( WI[ 1 ] ), 1.5, 1e-13, 'WI[1]' );
});

/**
* Returns a 4-by-4 column-major quasi-triangular matrix with a leading 2-by-2 block.
*
* @private
* @returns {Float64Array} matrix
*/
function blockT() {
	return new Float64Array([ 4.0, -1.5, 0.0, 0.0, 1.5, 4.0, 0.0, 0.0, 0.3, 0.4, 1.0, 0.0, 0.2, 0.1, 0.5, 2.0 ]); // eslint-disable-line max-len
}

/**
* Runs dtrsen on `blockT()` with the given workspace lengths.
*
* @private
* @param {string} job - job
* @param {Uint8Array} SELECT - selection
* @param {NonNegativeInteger} lwork - WORK length
* @param {NonNegativeInteger} liwork - IWORK length
* @returns {Array} outputs
*/
function runBlock( job, SELECT, lwork, liwork ) {
	const N = 4;
	const T = blockT();
	const Q = new Float64Array( N * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Int32Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	Q[ 0 ] = 1;
	Q[ 5 ] = 1;
	Q[ 10 ] = 1;
	Q[ 15 ] = 1;
	const info = dtrsen( job, 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, new Float64Array( lwork ), 1, 0, new Int32Array( liwork ), 1, 0 ); // eslint-disable-line max-len
	return [ info, M[ 0 ], s[ 0 ], sep[ 0 ], toArray( T ), toArray( Q ), toArray( WR ), toArray( WI ) ]; // eslint-disable-line max-len
}

test( 'dtrsen: minimum workspace is 2*M*(N-M) / M*(N-M) for job=both (ticket 0096)', function t() { // eslint-disable-line max-len
	// Selected 2x2 block plus a scalar: M = 3, N-M = 1, so WORK >= 6, IWORK >= 3.
	const SELECT = new Uint8Array([ 0, 1, 0, 1 ]);
	const big = runBlock( 'both', SELECT, 100, 100 );
	const min = runBlock( 'both', SELECT, 6, 3 );
	assert.deepEqual( min, big );
	assert.ok( big[ 2 ] > 0.0 && big[ 3 ] > 0.0, 'nontrivial s and sep' );

	// The old minimum (one element) used to be accepted and returned NaN:
	assert.throws( function throws() {
		runBlock( 'both', SELECT, 1, 3 );
	}, /WORK array must have at least 6 elements/ );
	assert.throws( function throws() {
		runBlock( 'both', SELECT, 5, 3 );
	}, RangeError );
	assert.throws( function throws() {
		runBlock( 'subspace', SELECT, 6, 2 );
	}, /IWORK array must have at least 3 elements/ );
});

test( 'dtrsen: minimum workspace is M*(N-M) for job=eigenvalues (ticket 0096)', function t() { // eslint-disable-line max-len
	// Unselected 2x2 block, selected scalar: M = 1, so WORK >= 3 (and IWORK >= 1).
	const SELECT = new Uint8Array([ 0, 0, 1, 0 ]);
	const big = runBlock( 'eigenvalues', SELECT, 100, 100 );
	const min = runBlock( 'eigenvalues', SELECT, 3, 1 );
	assert.deepEqual( min, big );
	assert.equal( big[ 1 ], 1 );
	assert.throws( function throws() {
		runBlock( 'eigenvalues', SELECT, 2, 1 );
	}, /WORK array must have at least 3 elements/ );
	assert.throws( function throws() {
		runBlock( 'eigenvalues', SELECT, 3, 0 );
	}, /IWORK array must have at least 1 elements/ );
	assert.throws( function throws() {
		runBlock( 'none', SELECT, 3, 1 );
	}, /WORK array must have at least 4 elements/ );
});

test( 'dtrsen: several non-leading selected eigenvalues move to consecutive leading positions, keeping their order (Q*T*Q^T reconstructs T)', function t() {
	const N = 5;
	const T0 = new Float64Array( N * N );
	const T = new Float64Array( N * N );
	const Q = new Float64Array( N * N );
	const SELECT = new Uint8Array([ 0, 1, 0, 1, 1 ]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const M = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const sep = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 100 );
	const expected = [ 2.0, 4.0, 5.0, 1.0, 3.0 ];
	let info;
	let sum;
	let err;
	let i;
	let j;
	let k;
	let l;
	for ( j = 0; j < N; j++ ) {
		T0[ j + ( j * N ) ] = j + 1.0;
		for ( i = 0; i < j; i++ ) {
			T0[ i + ( j * N ) ] = 0.5 / ( j - i );
		}
		Q[ j + ( j * N ) ] = 1.0;
	}
	T.set( T0 );

	// Three swaps in one call (positions 2 -> 1, 4 -> 2, 5 -> 3, 1-based), each to a different target:
	info = dtrsen( 'none', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, WR, 1, 0, WI, 1, 0, M, s, sep, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 3, 'M' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( WR[ i ] - expected[ i ] ) <= 1e-13, 'WR[' + i + ']: expected ' + expected[ i ] + ', got ' + WR[ i ] );
		assert.equal( WI[ i ], 0.0, 'WI[' + i + ']' );
		assert.ok( Math.abs( T[ i + ( i * N ) ] - expected[ i ] ) <= 1e-13, 'T(' + i + ',' + i + ')' );
		for ( k = i + 1; k < N; k++ ) {
			assert.equal( T[ k + ( i * N ) ], 0.0, 'T(' + k + ',' + i + ') is zero' );
		}
	}

	// Q * T * Q^T = T0, Q^T * Q = I:
	err = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( k = 0; k < N; k++ ) {
				for ( l = 0; l < N; l++ ) {
					sum += Q[ i + ( k * N ) ] * T[ k + ( l * N ) ] * Q[ j + ( l * N ) ];
				}
			}
			err = Math.max( err, Math.abs( sum - T0[ i + ( j * N ) ] ) );
			sum = 0.0;
			for ( k = 0; k < N; k++ ) {
				sum += Q[ k + ( i * N ) ] * Q[ k + ( j * N ) ];
			}
			err = Math.max( err, Math.abs( sum - ( ( i === j ) ? 1.0 : 0.0 ) ) );
		}
	}
	assert.ok( err <= 1e-13, 'reconstruction and orthogonality (err ' + err + ')' );
});
