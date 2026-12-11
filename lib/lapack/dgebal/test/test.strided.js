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

/**
* Converts a fixture SCALE array (Fortran, 1-based permutation indices) to the 0-based convention: entries outside the balanced block `ilo1..ihi1` (1-based) hold row/column indices and are decreased by one. When a permuting job isolates every row (`ilo1 = ihi1 = 1`), the routine returns early and the entry at `ilo1` is an index too.
*
* @private
* @param {Array<number>} scale - fixture SCALE values
* @param {number} ilo1 - 1-based `ilo` from the fixture
* @param {number} ihi1 - 1-based `ihi` from the fixture
* @param {string} job - balancing job (`'none'`, `'permute'`, `'scale'` or `'both'`)
* @returns {Array<number>} SCALE with 0-based permutation entries
*/
function toZeroBasedScale( scale, ilo1, ihi1, job ) {
	const permuted = ( job === 'permute' || job === 'both' );
	const out = scale.slice();
	let i;
	for ( i = 0; i < out.length; i++ ) {
		if ( i < ilo1 - 1 || i > ihi1 - 1 || ( permuted && ilo1 === ihi1 ) ) {
			out[ i ] -= 1;
		}
	}
	return out;
}

// TESTS //

test( 'dgebal: n0 (N=0 quick return)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	ilo[ 0 ] = -99;
	ihi[ 0 ] = -99;

	const SCALE = new Float64Array( 1 );
	const A = new Float64Array( 1 );
	const result = dgebal( 'both', 0, A, 1, 0, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( ilo[ 0 ], 0, 'ilo' );
	assert.equal( ihi[ 0 ], -1, 'ihi' );
});

test( 'dgebal: n1 (N=1)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = n1;
	const A = new Float64Array( [ 5.0 ] );
	const SCALE = new Float64Array( 1 );
	const result = dgebal( 'both', 1, A, 1, 1, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'none' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'permute' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'scale' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'permute' ), 1e-14, 'scale' );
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
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assert.deepEqual( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 'scale' );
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

test( 'dgebal: JOB=none overwrites ilo and ihi with 0 and N-1', function t() {
	const SCALE = new Float64Array( 3 );
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );
	const A = buildMatrix( 3, [ [ 1.0, 2.0, 3.0 ], [ 4.0, 5.0, 6.0 ], [ 7.0, 8.0, 9.0 ] ] );
	const info = dgebal( 'none', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( ilo[ 0 ], 0, 'ilo' );
	assert.equal( ihi[ 0 ], 2, 'ihi' );
	assert.deepEqual( toArray( SCALE ), [ 1.0, 1.0, 1.0 ], 'scale' );
});

test( 'dgebal: when the row search isolates every row, ilo = ihi = 0 (JOB=permute and JOB=both)', function t() {
	// Upper triangular: row 1 is isolated, then row 0 (l reaches 1, the reference's early return with ILO = IHI = 1):
	const jobs = [ 'permute', 'both' ];
	let SCALE;
	let ilo;
	let ihi;
	let A;
	let i;
	for ( i = 0; i < jobs.length; i++ ) {
		SCALE = new Float64Array( 2 );
		ilo = new Int32Array( [ -99 ] );
		ihi = new Int32Array( [ -99 ] );
		A = buildMatrix( 2, [ [ 1.0, 0.0 ], [ 2.0, 3.0 ] ] );
		assert.equal( dgebal( jobs[ i ], 2, A, 1, 2, 0, ilo, ihi, SCALE, 1, 0 ), 0, jobs[ i ] + ': info' );
		assert.equal( ilo[ 0 ], 0, jobs[ i ] + ': ilo' );
		assert.equal( ihi[ 0 ], 0, jobs[ i ] + ': ihi' );
		assert.deepEqual( toArray( SCALE ), [ 0.0, 1.0 ], jobs[ i ] + ': scale (0-based permutation indices)' );
		assert.deepEqual( toArray( A ), [ 1.0, 0.0, 2.0, 3.0 ], jobs[ i ] + ': A unchanged' );
	}
	// N = 1 is the same return:
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	assert.equal( dgebal( 'both', 1, new Float64Array( [ 5.0 ] ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0 ), 0, 'N=1: info' );
	assert.equal( ilo[ 0 ], 0, 'N=1: ilo' );
	assert.equal( ihi[ 0 ], 0, 'N=1: ihi' );
});

test( 'dgebal: a NaN in a row or column norm returns -3 with ilo, ihi bounding the block being scaled', function t() {
	let SCALE;
	let info;
	let ilo;
	let ihi;
	let A;

	// Row 3 and column 0 are isolated (reference ILO = 2, IHI = 3, 1-based); row 1 of the block holds a NaN:
	SCALE = new Float64Array( 4 );
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	A = buildMatrix( 4, [ [ 1.0, 0.0, 0.0, 0.0 ], [ 2.0, 5.0, 7.0, 0.0 ], [ 3.0, NaN, 8.0, 0.0 ], [ 4.0, 6.0, 9.0, 10.0 ] ] );
	info = dgebal( 'both', 4, A, 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, -3, 'both: info' );
	assert.equal( ilo[ 0 ], 1, 'both: ilo' );
	assert.equal( ihi[ 0 ], 2, 'both: ihi' );
	assert.equal( SCALE[ 0 ], 0.0, 'both: scale[0] (row/column 0 isolated in place)' );
	assert.equal( SCALE[ 3 ], 3.0, 'both: scale[3] (row/column 3 isolated in place)' );

	// JOB=scale: no permutation, so the block is the whole matrix:
	SCALE = new Float64Array( 4 );
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	A = buildMatrix( 4, [ [ 1.0, 0.0, 0.0, 0.0 ], [ 2.0, 5.0, 7.0, 0.0 ], [ 3.0, NaN, 8.0, 0.0 ], [ 4.0, 6.0, 9.0, 10.0 ] ] );
	info = dgebal( 'scale', 4, A, 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, -3, 'scale: info' );
	assert.equal( ilo[ 0 ], 0, 'scale: ilo' );
	assert.equal( ihi[ 0 ], 3, 'scale: ihi' );
});
