/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { powi } from '../../../util.js';
import dggbal from './../lib/strided.js';

// FIXTURES //

import job_n from './fixtures/job_n.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import job_p from './fixtures/job_p.json' with { type: 'json' };
import job_s from './fixtures/job_s.json' with { type: 'json' };
import job_b from './fixtures/job_b.json' with { type: 'json' };
import job_p_isolated from './fixtures/job_p_isolated.json' with { type: 'json' };
import job_b_5x5 from './fixtures/job_b_5x5.json' with { type: 'json' };
import job_p_diagonal from './fixtures/job_p_diagonal.json' with { type: 'json' };
import job_s_trivial from './fixtures/job_s_trivial.json' with { type: 'json' };
import job_b_2x2 from './fixtures/job_b_2x2.json' with { type: 'json' };
import job_p_5x5 from './fixtures/job_p_5x5.json' with { type: 'json' };
import job_b_dense from './fixtures/job_b_dense.json' with { type: 'json' };
import job_s_wide_range from './fixtures/job_s_wide_range.json' with { type: 'json' };
import job_s_iter_limit from './fixtures/job_s_iter_limit.json' with { type: 'json' };
import job_s_gamma_zero from './fixtures/job_s_gamma_zero.json' with { type: 'json' };
import job_s_row_max_in_b from './fixtures/job_s_row_max_in_b.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise identical (exact comparison against the Fortran reference).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Build a column-major Float64Array from column arrays.
*
* @private
* @param {number} N - matrix order
* @param {Array<Array<number>>} cols - array of column arrays (each length N)
* @returns {Float64Array} column-major matrix
*/
function buildMatrix( N, cols ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < cols.length; j += 1 ) {
		for ( i = 0; i < N; i += 1 ) {
			out[ i + ( j * N ) ] = cols[ j ][ i ];
		}
	}
	return out;
}

/**
* Extract the real matrix as a flat array (column-by-column).
*
* @private
* @param {Float64Array} M - matrix data
* @param {integer} LDA - leading dimension
* @param {integer} n - number of rows
* @param {integer} m - number of columns
* @returns {Array} flat array
*/
function extractMatrix( M, LDA, n, m ) {
	const result = [];
	let i, j;
	for ( j = 0; j < m; j += 1 ) {
		for ( i = 0; i < n; i += 1 ) {
			result.push( M[ ( j * LDA ) + i ] );
		}
	}
	return result;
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
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Converts a Fortran (1-based) LSCALE/RSCALE fixture to the 0-based convention: entries outside the balanced block hold permutation indices, which are decreased by one.
*
* @private
* @param {Array<number>} scale - Fortran scale array
* @param {integer} ilo - Fortran (1-based) ILO
* @param {integer} ihi - Fortran (1-based) IHI
* @returns {Array<number>} converted copy
*/
function toZeroBasedScale( scale, ilo, ihi ) {
	const out = scale.slice();
	let i;
	for ( i = 0; i < out.length; i++ ) {
		if ( i < ilo - 1 || i > ihi - 1 ) {
			out[ i ] -= 1;
		}
	}
	return out;
}

// TESTS //

test( 'dggbal is a function', function t() {
	assert.strictEqual( typeof dggbal, 'function', 'is a function' );
});

test( 'dggbal: JOB=none, 4x4 - sets ilo=0, ihi=N-1, scales=1', function t() {
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );

	const tc = job_n;
	const n = 4;
	const A = buildMatrix( n, [
		[ 1, 5, 0, 0 ],
		[ 3, 7, 0, 0 ],
		[ 0, 0, 9, 0 ],
		[ 0, 0, 0, 1 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0, 0, 0 ],
		[ 0, 1, 0, 0 ],
		[ 0, 0, 1, 0 ],
		[ 0, 0, 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'none', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
});

test( 'dggbal: N=0 - quick return', function t() {
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );

	const tc = n_zero;
	const A = new Float64Array( 2 );
	const B = new Float64Array( 2 );
	const lscale = new Float64Array( 1 );
	const rscale = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const result = dggbal( 'both', 0, A, 1, 1, 0, B, 1, 1, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
});

test( 'dggbal: N=1 - quick return with scales=1', function t() {
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );

	const tc = n_one;
	const n = 1;
	const A = new Float64Array( [ 5.0 ] );
	const B = new Float64Array( [ 1.0 ] );
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'both', n, A, 1, 1, 0, B, 1, 1, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
});

test( 'dggbal: JOB=permute, 4x4 - permute only', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p;
	const n = 4;
	const A = buildMatrix( n, [
		[ 1, 0, 0, 0 ],
		[ 2, 3, 5, 0 ],
		[ 0, 4, 6, 7 ],
		[ 0, 0, 0, 8 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0, 0, 0 ],
		[ 0, 1, 0, 0 ],
		[ 0, 0, 1, 0 ],
		[ 0, 0, 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'permute', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=scale, 3x3 - scale only', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_s;
	const n = 3;
	const A = buildMatrix( n, [
		[ 1e3, 1, 1e-3 ],
		[ 1, 1, 1 ],
		[ 1e-3, 1, 1e3 ]
	]);
	const B = buildMatrix( n, [
		[ 1e3, 1, 1e-3 ],
		[ 1, 1, 1 ],
		[ 1e-3, 1, 1e3 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=both, 4x4 - both permute and scale', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b;
	const n = 4;
	const A = buildMatrix( n, [
		[ 1, 4, 0.1, 0.01 ],
		[ 3, 5, 3, 0.1 ],
		[ 0.1, 2, 6, 3 ],
		[ 0.01, 0.1, 4, 7 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0.5, 0.01, 0 ],
		[ 0.5, 1, 0.5, 0.01 ],
		[ 0.01, 0.5, 1, 0.5 ],
		[ 0, 0.01, 0.5, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'both', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=permute, 3x3 - isolated eigenvalue', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p_isolated;
	const n = 3;
	const A = buildMatrix( n, [
		[ 1, 3, 0 ],
		[ 2, 4, 0 ],
		[ 0, 0, 5 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0.5, 0 ],
		[ 0.5, 1, 0 ],
		[ 0, 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'permute', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=both, 5x5 - scaling iteration', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b_5x5;
	const n = 5;
	const A = buildMatrix( n, [
		[ 1e2, 1, 1e-2, 0, 0 ],
		[ 1, 1e2, 1, 1e-2, 0 ],
		[ 1e-2, 1, 1e2, 1, 1e-2 ],
		[ 0, 1e-2, 1, 1e2, 1 ],
		[ 0, 0, 1e-2, 1, 1e2 ]
	]);
	const B = buildMatrix( n, [
		[ 1e2, 0, 0, 0, 0 ],
		[ 0, 1e2, 0, 0, 0 ],
		[ 0, 0, 1e2, 0, 0 ],
		[ 0, 0, 0, 1e2, 0 ],
		[ 0, 0, 0, 0, 1e2 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'both', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=permute, 3x3 diagonal - everything isolated', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p_diagonal;
	const n = 3;
	const A = buildMatrix( n, [
		[ 1, 0, 0 ],
		[ 0, 2, 0 ],
		[ 0, 0, 3 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0, 0 ],
		[ 0, 1, 0 ],
		[ 0, 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'permute', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
});

test( 'dggbal: JOB=scale, 2x2 diagonal - trivial scaling', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_s_trivial;
	const n = 2;
	const A = buildMatrix( n, [
		[ 1, 0 ],
		[ 0, 2 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0 ],
		[ 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
});

test( 'dggbal: JOB=both, 2x2 dense', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b_2x2;
	const n = 2;
	const A = buildMatrix( n, [
		[ 1, 4 ],
		[ 2, 6 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0.5 ],
		[ 0.5, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'both', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=permute, 5x5 with two isolated rows/cols', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p_5x5;
	const n = 5;
	const A = buildMatrix( n, [
		[ 1, 0, 0, 0, 0 ],
		[ 0, 2, 4, 1, 0 ],
		[ 0, 3, 5, 3, 0 ],
		[ 0, 1, 2, 6, 0 ],
		[ 0, 0, 0, 0, 7 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 0, 0, 0, 0 ],
		[ 0, 1, 0, 0, 0 ],
		[ 0, 0, 1, 0, 0 ],
		[ 0, 0, 0, 1, 0 ],
		[ 0, 0, 0, 0, 1 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'permute', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=both, 3x3 fully dense', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b_dense;
	const n = 3;
	const A = buildMatrix( n, [
		[ 1, 6, 12 ],
		[ 2, 8, 14 ],
		[ 4, 10, 16 ]
	]);
	const B = buildMatrix( n, [
		[ 1, 4, 7 ],
		[ 2, 5, 8 ],
		[ 3, 6, 9 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'both', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=scale, 3x3 scaled by 10^0, 10^37, 10^-23 - scale factors 10^IR for |IR| up to 33 match gfortran\'s integer power', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const tc = job_s_wide_range;
	const n = 3;

	// Columns of A and B (buildMatrix takes columns). Fortran: A(I,J) = C(I,J)*1.0D(E(I)-E(J)), E = (0, 37, -23); B likewise. SCLFAC**IR here is libgcc's binary exponentiation, which differs from Math.pow( 10, IR ) for the IR = -33 and -28 this case reaches.
	const A = buildMatrix( n, [
		[ 1.3, 3.1 * 1e37, 0.7 * 1e-23 ],
		[ 2.7 * 1e-37, 1.7, 1.9 * 1e-60 ],
		[ 0.9 * 1e23, 2.2 * 1e60, 2.9 ]
	]);
	const B = buildMatrix( n, [
		[ 2.3, 1.4 * 1e37, 2.6 * 1e-23 ],
		[ 0.6 * 1e-37, 3.3, 1.2 * 1e-60 ],
		[ 1.1 * 1e23, 0.8 * 1e60, 1.8 ]
	]);
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=scale, 3x3 - leaving the scaling iteration at its limit still applies the scale factors (Fortran: IT > NRP2, GO TO 350)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const tc = job_s_iter_limit;
	const n = 3;

	// Same pencil as the iteration-limit test below, compared bit for bit with the Fortran output.
	const A = buildMatrix( n, [ [ 0.0, 0.1, 0.0 ], [ 0.0, 10.0, 0.0 ], [ 0.0, 100.0, 100.0 ] ] );
	const B = buildMatrix( n, [ [ 100.0, 0.0, 0.0 ], [ 0.0, 1e5, 1e-5 ], [ 0.0, 1e4, 1e-6 ] ] );
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=scale, 3x3 - every |entry| = 1 makes GAMMA = 0 on the first iteration, and the scale factors are still set to 1 (Fortran: GAMMA = 0, GO TO 350)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const tc = job_s_gamma_zero;
	const n = 3;

	// Columns of A and B; all entries are +1 or -1, so every log10 |entry| is 0.
	const A = buildMatrix( n, [ [ 1.0, -1.0, 1.0 ], [ -1.0, 1.0, 1.0 ], [ 1.0, 1.0, -1.0 ] ] );
	const B = buildMatrix( n, [ [ 1.0, 1.0, -1.0 ], [ 1.0, -1.0, 1.0 ], [ -1.0, 1.0, 1.0 ] ] );
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});

test( 'dggbal: JOB=scale, 3x3 - scaling iteration stops at the iteration limit (IT > NRP2)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const n = 3;

	// Column-major; the conjugate gradient iteration on this pair runs past NRP2 = NR + 2 iterations without CMAX < 1/2, so it exits through the iteration limit (Fortran: IT > NRP2, falls through to label 350, where SFMIN is computed).
	const A0 = new Float64Array( [ 0.0, 0.1, 0.0, 0.0, 10.0, 0.0, 0.0, 100.0, 100.0 ] ); // eslint-disable-line max-len
	const B0 = new Float64Array( [ 100.0, 0.0, 0.0, 0.0, 1e5, 1e-5, 0.0, 1e4, 1e-6 ] ); // eslint-disable-line max-len
	const A = new Float64Array( A0 );
	const B = new Float64Array( B0 );
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const work = new Float64Array( 6 * n );
	let expected;
	let i;
	let j;
	dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( ilo[ 0 ], 0, 'ilo' );
	assert.strictEqual( ihi[ 0 ], n - 1, 'ihi' );

	// Scale factors are finite integer powers of SCLFAC = 10...
	for ( i = 0; i < n; i++ ) {
		assert.strictEqual( lscale[ i ], powi( 10.0, Math.round( Math.log10( lscale[ i ] ) ) ), 'lscale[' + i + ']' ); // eslint-disable-line max-len
		assert.strictEqual( rscale[ i ], powi( 10.0, Math.round( Math.log10( rscale[ i ] ) ) ), 'rscale[' + i + ']' ); // eslint-disable-line max-len
	}

	// ...and the outputs are diag(LSCALE) * (A, B) * diag(RSCALE).
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < n; i++ ) {
			expected = A0[ i + ( j * n ) ] * lscale[ i ] * rscale[ j ];
			assert.ok( Math.abs( A[ i + ( j * n ) ] - expected ) <= 1e-14 * Math.abs( expected ), 'a(' + i + ',' + j + ')' ); // eslint-disable-line max-len
			expected = B0[ i + ( j * n ) ] * lscale[ i ] * rscale[ j ];
			assert.ok( Math.abs( B[ i + ( j * n ) ] - expected ) <= 1e-14 * Math.abs( expected ), 'b(' + i + ',' + j + ')' ); // eslint-disable-line max-len
		}
	}
});

test( 'dggbal: JOB=scale, 2x2 - the largest entry of a row is in B, near overflow, and bounds the row scaling (ticket 0058)', function t() {
	const tc = job_s_row_max_in_b;
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ Math.pow( 2.0, 100 ), 0.0, Math.pow( 2.0, -800 ), Math.pow( 2.0, 600 ) ] ); // eslint-disable-line max-len
	const B = new Float64Array( [ 0.0, 1.0, Math.pow( 2.0, 1000 ), 0.0 ] );
	const lscale = new Float64Array( n );
	const rscale = new Float64Array( n );
	const result = dggbal( 'scale', n, A, 1, n, 0, B, 1, n, 0, ilo, ihi, lscale, 1, 0, rscale, 1, 0, new Float64Array( 6 * n ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, tc.info, 'info' );
	assert.strictEqual( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.strictEqual( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayEqual( toArray( lscale ), toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 'lscale' );
	assertArrayEqual( toArray( rscale ), toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 'rscale' );
	assertArrayEqual( extractMatrix( A, n, n, n ), tc.a, 'a' );
	assertArrayEqual( extractMatrix( B, n, n, n ), tc.b, 'b' );
});
