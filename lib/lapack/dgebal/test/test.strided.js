/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgebal from './../lib/strided.js';

// FIXTURES //

import n1 from './fixtures/n1.json' with { type: 'json' };
import job_n from './fixtures/job_n.json' with { type: 'json' };
import job_p from './fixtures/job_p.json' with { type: 'json' };
import job_s from './fixtures/job_s.json' with { type: 'json' };
import job_b from './fixtures/job_b.json' with { type: 'json' };
import diagonal from './fixtures/diagonal.json' with { type: 'json' };
import perm_and_scale from './fixtures/perm_and_scale.json' with { type: 'json' };
import col_isolation from './fixtures/col_isolation.json' with { type: 'json' };
import scale_bound_ra_blocks_undo from './fixtures/scale_bound_ra_blocks_undo.json' with { type: 'json' };
import scale_bound_sfmax2_equal from './fixtures/scale_bound_sfmax2_equal.json' with { type: 'json' };
import scale_bound_sfmin2_equal from './fixtures/scale_bound_sfmin2_equal.json' with { type: 'json' };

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
* Build a column-major Float64Array from column arrays.
*
* @param {number} N - matrix order
* @param {Array<Array<number>>} cols - array of column arrays (each length N)
* @returns {Float64Array} column-major matrix
*/
function buildMatrix( N, cols ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < cols.length; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out[ i + ( j * N ) ] = cols[ j ][ i ];
		}
	}
	return out;
}

/**
* Extract column j (0-based) from a column-major N x N matrix.
*
* @param {Float64Array} A - matrix
* @param {number} N - order
* @param {number} j - column index (0-based)
* @returns {Array<number>} column values
*/
function getCol( A, N, j ) {
	const out = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		out.push( A[ i + ( j * N ) ] );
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

test( 'dgebal: n0 (N=0 quick return)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const SCALE = new Float64Array( 1 );
	const A = new Float64Array( 1 );
	const result = dgebal( 'both', 0, A, 1, 0, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( ilo[ 0 ], 1, 'ilo' );
	assert.equal( ihi[ 0 ], 0, 'ihi' );
});

test( 'dgebal: n1 (N=1)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = n1;
	const A = new Float64Array( [ 5.0 ] );
	const SCALE = new Float64Array( 1 );
	const result = dgebal( 'both', 1, A, 1, 1, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
});

test( 'dgebal: job_n (JOB=N, no balancing)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_n;
	const N = 3;
	const A = buildMatrix( N, [
		[ 1, 4, 7 ],
		[ 2, 5, 8 ],
		[ 3, 6, 9 ]
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'none', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
});

test( 'dgebal: job_p (JOB=P, permute only)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p;
	const N = 4;
	const A = buildMatrix( N, [
		[ 1, 0, 0, 0 ],  // col 1
		[ 2, 5, 8, 0 ],  // col 2
		[ 3, 6, 9, 0 ],  // col 3
		[ 0, 0, 0, 4 ]   // col 4
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'permute', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
	assertArrayClose( getCol( A, N, 0 ), tc.A, 1e-14, 'A col1' );
	assertArrayClose( getCol( A, N, 1 ), tc.A2, 1e-14, 'A col2' );
	assertArrayClose( getCol( A, N, 2 ), tc.A3, 1e-14, 'A col3' );
	assertArrayClose( getCol( A, N, 3 ), tc.A4, 1e-14, 'A col4' );
});

test( 'dgebal: job_s (JOB=S, scale only)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_s;
	const N = 3;
	const A = buildMatrix( N, [
		[ 1, 1000, 0 ],      // col 1
		[ 0, 1, 1000 ],      // col 2
		[ 0, 0, 1 ]          // col 3
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'scale', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
	assertArrayClose( getCol( A, N, 0 ), tc.A1, 1e-14, 'A col1' );
	assertArrayClose( getCol( A, N, 1 ), tc.A2, 1e-14, 'A col2' );
	assertArrayClose( getCol( A, N, 2 ), tc.A3, 1e-14, 'A col3' );
});

test( 'dgebal: job_b (JOB=B, both permute and scale)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b;
	const N = 4;
	const A = buildMatrix( N, [
		[ 1, 100, 0, 0 ],       // col 1
		[ 0, 2, 0.01, 0 ],      // col 2
		[ 0, 300, 3, 0 ],       // col 3
		[ 0, 0, 0, 4 ]          // col 4
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'both', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
	assertArrayClose( getCol( A, N, 0 ), tc.A1, 1e-14, 'A col1' );
	assertArrayClose( getCol( A, N, 1 ), tc.A2, 1e-14, 'A col2' );
	assertArrayClose( getCol( A, N, 2 ), tc.A3, 1e-14, 'A col3' );
	assertArrayClose( getCol( A, N, 3 ), tc.A4, 1e-14, 'A col4' );
});

test( 'dgebal: diagonal (already balanced diagonal matrix)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = diagonal;
	const N = 3;
	const A = buildMatrix( N, [
		[ 2, 0, 0 ],
		[ 0, 3, 0 ],
		[ 0, 0, 5 ]
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'both', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
});

test( 'dgebal: perm_and_scale (5x5 with permutations on both ends)', function t() { // eslint-disable-line max-len
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = perm_and_scale;
	const N = 5;
	const A = buildMatrix( N, [
		[ 1, 0, 0, 0, 0 ],         // col 1
		[ 0, 2, 0.001, 0, 0 ],     // col 2
		[ 0, 1000, 3, 0.002, 0 ],  // col 3
		[ 0, 0, 500, 4, 0 ],       // col 4
		[ 0, 0, 0, 0, 5 ]          // col 5
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'both', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
	assertArrayClose( getCol( A, N, 0 ), tc.A1, 1e-14, 'A col1' );
	assertArrayClose( getCol( A, N, 1 ), tc.A2, 1e-14, 'A col2' );
	assertArrayClose( getCol( A, N, 2 ), tc.A3, 1e-14, 'A col3' );
	assertArrayClose( getCol( A, N, 3 ), tc.A4, 1e-14, 'A col4' );
	assertArrayClose( getCol( A, N, 4 ), tc.A5, 1e-14, 'A col5' );
});

test( 'dgebal: col_isolation (JOB=P with column isolation)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = col_isolation;
	const N = 4;
	const A = buildMatrix( N, [
		[ 7, 0, 0, 0 ],  // col 1
		[ 1, 4, 6, 0 ],  // col 2
		[ 2, 5, 8, 0 ],  // col 3
		[ 3, 0, 0, 9 ]   // col 4
	]);
	const SCALE = new Float64Array( N );
	const result = dgebal( 'permute', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assertArrayClose( toArray( SCALE ), tc.scale, 1e-14, 'scale' );
	assertArrayClose( getCol( A, N, 0 ), tc.A1, 1e-14, 'A col1' );
	assertArrayClose( getCol( A, N, 1 ), tc.A2, 1e-14, 'A col2' );
	assertArrayClose( getCol( A, N, 2 ), tc.A3, 1e-14, 'A col3' );
	assertArrayClose( getCol( A, N, 3 ), tc.A4, 1e-14, 'A col4' );
});

/**
* Balances a 3-by-3 matrix of powers of two (`null` entries are zero) and asserts the result equals the reference exactly (scaling by powers of two is exact).
*
* @private
* @param {Object} tc - fixture
* @param {Array} exps - column-major base-2 exponents of the entries
*/
function runPow2Case( tc, exps ) {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const SCALE = new Float64Array( 3 );
	const A = new Float64Array( exps.map( function map( e ) {
		return ( e === null ) ? 0.0 : Math.pow( 2.0, e );
	}) );
	const info = dgebal( 'both', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi, 'ihi' );
	assert.deepEqual( toArray( SCALE ), tc.scale, 'scale' );
	assert.deepEqual( toArray( A ), tc.A, 'A' );
}

test( 'dgebal: scaling stops where an entry outside the active block would exceed SFMAX2 (ticket 0058)', function t() {
	runPow2Case( scale_bound_ra_blocks_undo, [ null, -3, null, 0, null, null, 1000, null, 1000 ] );
});

test( 'dgebal: scaling stops when a norm meets SFMAX2 exactly, and steps down when g equals r (ticket 0058)', function t() {
	runPow2Case( scale_bound_sfmax2_equal, [ -969, null, 969, null, null, 0, 975, -969, null ] );
});

test( 'dgebal: scaling stops when a norm meets SFMIN2 exactly (ticket 0058)', function t() {
	runPow2Case( scale_bound_sfmin2_equal, [ null, -970, null, -968, null, 970, null, null, null ] );
});
