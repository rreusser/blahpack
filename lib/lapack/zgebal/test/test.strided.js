/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgebal from './../lib/strided.js';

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
* Build a column-major Complex128Array from interleaved re/im column data.
*
* @param {number} N - matrix order
* @param {number} LDA - leading dimension (in complex elements)
* @param {Array<Array<number>>} cols - array of column data, each is interleaved [re0,im0,re1,im1,...] of length 2*N
* @returns {Complex128Array} column-major matrix with LDA rows
*/
function buildComplexMatrix( N, LDA, cols ) {
	const out = new Complex128Array( LDA * cols.length );
	let col;
	const ov = reinterpret( out, 0 );
	let i, j;
	for ( j = 0; j < cols.length; j++ ) {
		col = cols[ j ];
		for ( i = 0; i < N; i++ ) {
			ov[ ( j * LDA + i ) * 2 ] = col[ i * 2 ];
			ov[ ( j * LDA + i ) * 2 + 1 ] = col[ i * 2 + 1 ];
		}
	}
	return out;
}

/**
* Extract column j (0-based) as interleaved Float64 array of length 2*N.
*/
function extractColumn( A, N, LDA, j ) {
	const out = [];
	const av = reinterpret( A, 0 );
	let i;
	for ( i = 0; i < N; i++ ) {
		out.push( av[ ( j * LDA + i ) * 2 ] );
		out.push( av[ ( j * LDA + i ) * 2 + 1 ] );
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

test( 'zgebal: n0 - N=0 quick return', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	ilo[ 0 ] = -99;
	ihi[ 0 ] = -99;

	const A = new Complex128Array( 0 );
	const SCALE = new Float64Array( 0 );
	const result = zgebal( 'both', 0, A, 1, 1, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( ilo[ 0 ], 0, 'ilo' );
	assert.equal( ihi[ 0 ], -1, 'ihi' );
});

test( 'zgebal: n1 - N=1', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = n1;
	const A = new Complex128Array( 1 );
	const av = reinterpret( A, 0 );
	av[ 0 ] = 5.0;
	av[ 1 ] = 3.0;
	const SCALE = new Float64Array( 1 );
	const result = zgebal( 'both', 1, A, 1, 1, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
	assertArrayClose( toArray( av ).slice( 0, 2 ), tc.A, 1e-14, 'A' );
});

test( 'zgebal: job_n - JOB=N no balancing', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_n;
	const A = buildComplexMatrix( 3, 3, [
		[ 1.0, 0.5, 4.0, 2.0, 7.0, 0.0 ],
		[ 2.0, 1.0, 5.0, 0.0, 8.0, 3.0 ],
		[ 3.0, 0.0, 6.0, 1.5, 9.0, 0.5 ]
	]);
	const SCALE = new Float64Array( 3 );
	const result = zgebal( 'none', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'none' ), 1e-14, 'scale' );
});

test( 'zgebal: job_p - JOB=P permute only', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_p;
	const A = buildComplexMatrix( 4, 4, [
		[ 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ],
		[ 2.0, 1.0, 5.0, 2.0, 8.0, 1.0, 0.0, 0.0 ],
		[ 3.0, 0.0, 6.0, 0.0, 9.0, 0.5, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 3.0 ]
	]);
	const SCALE = new Float64Array( 4 );
	const result = zgebal( 'permute', 4, A, 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'permute' ), 1e-14, 'scale' );
	assertArrayClose( extractColumn( A, 4, 4, 0 ), tc.A1, 1e-14, 'A col 1' );
	assertArrayClose( extractColumn( A, 4, 4, 1 ), tc.A2, 1e-14, 'A col 2' );
	assertArrayClose( extractColumn( A, 4, 4, 2 ), tc.A3, 1e-14, 'A col 3' );
	assertArrayClose( extractColumn( A, 4, 4, 3 ), tc.A4, 1e-14, 'A col 4' );
});

test( 'zgebal: job_s - JOB=S scale only', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_s;
	const A = buildComplexMatrix( 3, 3, [
		[ 1.0, 0.5, 1000.0, 500.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 1.0, 0.5, 1000.0, 200.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 1.0, 0.5 ]
	]);
	const SCALE = new Float64Array( 3 );
	const result = zgebal( 'scale', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'scale' ), 1e-14, 'scale' );
	assertArrayClose( extractColumn( A, 3, 3, 0 ), tc.A1, 1e-14, 'A col 1' );
	assertArrayClose( extractColumn( A, 3, 3, 1 ), tc.A2, 1e-14, 'A col 2' );
	assertArrayClose( extractColumn( A, 3, 3, 2 ), tc.A3, 1e-14, 'A col 3' );
});

test( 'zgebal: job_b - JOB=B both permute and scale', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = job_b;
	const A = buildComplexMatrix( 4, 4, [
		[ 1.0, 0.0, 100.0, 50.0, 0.0, 0.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 2.0, 1.0, 0.01, 0.005, 0.0, 0.0 ],
		[ 0.0, 0.0, 300.0, 100.0, 3.0, 0.5, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 2.0 ]
	]);
	const SCALE = new Float64Array( 4 );
	const result = zgebal( 'both', 4, A, 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
	assertArrayClose( extractColumn( A, 4, 4, 0 ), tc.A1, 1e-14, 'A col 1' );
	assertArrayClose( extractColumn( A, 4, 4, 1 ), tc.A2, 1e-14, 'A col 2' );
	assertArrayClose( extractColumn( A, 4, 4, 2 ), tc.A3, 1e-14, 'A col 3' );
	assertArrayClose( extractColumn( A, 4, 4, 3 ), tc.A4, 1e-14, 'A col 4' );
});

test( 'zgebal: diagonal - already balanced matrix', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = diagonal;
	const A = buildComplexMatrix( 3, 3, [
		[ 2.0, 1.0, 0.0, 0.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 3.0, 2.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 5.0, 0.5 ]
	]);
	const SCALE = new Float64Array( 3 );
	const result = zgebal( 'both', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
});

test( 'zgebal: perm_and_scale - 5x5 with permutations on both ends', function t() { // eslint-disable-line max-len
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = perm_and_scale;
	const A = buildComplexMatrix( 5, 5, [
		[ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 2.0, 1.0, 0.001, 0.0005, 0.0, 0.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 1000.0, 500.0, 3.0, 1.0, 0.002, 0.001, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 500.0, 250.0, 4.0, 2.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0, 0.0 ]
	]);
	const SCALE = new Float64Array( 5 );
	const result = zgebal( 'both', 5, A, 1, 5, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 1e-14, 'scale' );
	assertArrayClose( extractColumn( A, 5, 5, 0 ), tc.A1, 1e-14, 'A col 1' );
	assertArrayClose( extractColumn( A, 5, 5, 1 ), tc.A2, 1e-14, 'A col 2' );
	assertArrayClose( extractColumn( A, 5, 5, 2 ), tc.A3, 1e-14, 'A col 3' );
	assertArrayClose( extractColumn( A, 5, 5, 3 ), tc.A4, 1e-14, 'A col 4' );
	assertArrayClose( extractColumn( A, 5, 5, 4 ), tc.A5, 1e-14, 'A col 5' );
});

test( 'zgebal: col_isolation - JOB=P with column isolation', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );

	const tc = col_isolation;
	const A = buildComplexMatrix( 4, 4, [
		[ 7.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ],
		[ 1.0, 0.5, 4.0, 2.0, 6.0, 1.0, 0.0, 0.0 ],
		[ 2.0, 0.0, 5.0, 0.0, 8.0, 0.5, 0.0, 0.0 ],
		[ 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 9.0, 3.0 ]
	]);
	const SCALE = new Float64Array( 4 );
	const result = zgebal( 'permute', 4, A, 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( result, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assertArrayClose( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'permute' ), 1e-14, 'scale' );
	assertArrayClose( extractColumn( A, 4, 4, 0 ), tc.A1, 1e-14, 'A col 1' );
	assertArrayClose( extractColumn( A, 4, 4, 1 ), tc.A2, 1e-14, 'A col 2' );
	assertArrayClose( extractColumn( A, 4, 4, 2 ), tc.A3, 1e-14, 'A col 3' );
	assertArrayClose( extractColumn( A, 4, 4, 3 ), tc.A4, 1e-14, 'A col 4' );
});

test( 'zgebal: balancing is exactly equivariant when A is scaled by 2^-600 and 2^600 (ticket 0142)', function t() {
	const scales = [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ];
	const N = 3;

	// Dense, badly scaled matrix (column-major, interleaved re/im):
	const X = [
		1.0, 0.5, 3e3, -2e3, 4e-3, 1e-3,
		2e-3, -1e-3, 2.0, 1.5, 5e-6, 2e-6,
		6e2, 3e2, 7e5, -4e5, 3.0, -0.5
	];
	const SCALE0 = new Float64Array( N );
	const ilo0 = new Int32Array( 1 );
	const ihi0 = new Int32Array( 1 );
	const A0 = new Complex128Array( X );
	const info0 = zgebal( 'both', N, A0, 1, N, 0, ilo0, ihi0, SCALE0, 1, 0 );
	const A0v = reinterpret( A0, 0 );
	let SCALE;
	let info;
	let ilo;
	let ihi;
	let Av;
	let s;
	let A;
	let i;
	let k;

	// The test must actually balance (otherwise the `ca`/`ra` sites are not reached):
	assert.notDeepStrictEqual( SCALE0, new Float64Array( [ 1.0, 1.0, 1.0 ] ), 'balancing happened' ); // eslint-disable-line max-len
	for ( k = 0; k < scales.length; k++ ) {
		s = scales[ k ];
		A = new Complex128Array( X.map( function scale( v ) {
			return v * s;
		}));
		SCALE = new Float64Array( N );
		ilo = new Int32Array( 1 );
		ihi = new Int32Array( 1 );
		info = zgebal( 'both', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
		assert.strictEqual( info, info0, 'info' );
		assert.strictEqual( ilo[ 0 ], ilo0[ 0 ], 'ilo' );
		assert.strictEqual( ihi[ 0 ], ihi0[ 0 ], 'ihi' );
		assert.deepStrictEqual( SCALE, SCALE0, 'SCALE (s=' + s + ')' );
		Av = reinterpret( A, 0 );
		for ( i = 0; i < Av.length; i++ ) {
			assert.strictEqual( Av[ i ], A0v[ i ] * s, 'A[' + i + '] (s=' + s + ')' ); // eslint-disable-line max-len
		}
	}
});

/**
* Balances a 3-by-3 matrix whose entries are real or imaginary powers of two and asserts the result equals the reference exactly (scaling by powers of two is exact).
*
* @private
* @param {Object} tc - fixture
* @param {Array} entries - column-major `[ exponent, isImaginary ]` pairs (`null` for a zero entry)
*/
function runPow2Case( tc, entries ) {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const SCALE = new Float64Array( 3 );
	const A = new Complex128Array( 9 );
	const av = reinterpret( A, 0 );
	let info;
	let k;
	for ( k = 0; k < 9; k++ ) {
		if ( entries[ k ] !== null ) {
			av[ ( 2 * k ) + entries[ k ][ 1 ] ] = Math.pow( 2.0, entries[ k ][ 0 ] );
		}
	}
	info = zgebal( 'both', 3, A, 1, 3, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( ilo[ 0 ], tc.ilo - 1, 'ilo' );
	assert.equal( ihi[ 0 ], tc.ihi - 1, 'ihi' );
	assert.deepEqual( toArray( SCALE ), toZeroBasedScale( tc.scale, tc.ilo, tc.ihi, 'both' ), 'scale' );
	assert.deepEqual( extractColumn( A, 3, 3, 0 ), tc.A1, 'A col1' );
	assert.deepEqual( extractColumn( A, 3, 3, 1 ), tc.A2, 'A col2' );
	assert.deepEqual( extractColumn( A, 3, 3, 2 ), tc.A3, 'A col3' );
}

test( 'zgebal: scaling stops where an entry outside the active block would exceed SFMAX2 (ticket 0058)', function t() {
	runPow2Case( scale_bound_ra_blocks_undo, [ null, [ -3, 1 ], null, [ 0, 0 ], null, null, [ 1000, 1 ], null, [ 1000, 0 ] ] ); // eslint-disable-line max-len
});

test( 'zgebal: scaling stops when a norm meets SFMAX2 exactly, and steps down when g equals r (ticket 0058)', function t() {
	runPow2Case( scale_bound_sfmax2_equal, [ [ -969, 0 ], null, [ 969, 1 ], null, null, [ 0, 0 ], [ 975, 0 ], [ -969, 1 ], null ] ); // eslint-disable-line max-len
});

test( 'zgebal: scaling stops when a norm meets SFMIN2 exactly (ticket 0058)', function t() {
	runPow2Case( scale_bound_sfmin2_equal, [ null, [ -970, 1 ], null, [ -968, 0 ], null, [ 970, 1 ], null, null, null ] ); // eslint-disable-line max-len
});

test( 'zgebal: JOB=none overwrites ilo and ihi with 0 and N-1', function t() {
	const SCALE = new Float64Array( 2 );
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );
	const A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, -1.0, 4.0, 2.0 ] );
	const info = zgebal( 'none', 2, A, 1, 2, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( ilo[ 0 ], 0, 'ilo' );
	assert.equal( ihi[ 0 ], 1, 'ihi' );
	assert.deepEqual( toArray( SCALE ), [ 1.0, 1.0 ], 'scale' );
});

test( 'zgebal: when the row search isolates every row, ilo = ihi = 0 (JOB=permute and JOB=both)', function t() {
	// Upper triangular: row 1 is isolated, then row 0 (the reference's early return with ILO = IHI = 1):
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
		A = new Complex128Array( [ 1.0, 1.0, 0.0, 0.0, 2.0, -1.0, 3.0, 0.5 ] );
		assert.equal( zgebal( jobs[ i ], 2, A, 1, 2, 0, ilo, ihi, SCALE, 1, 0 ), 0, jobs[ i ] + ': info' );
		assert.equal( ilo[ 0 ], 0, jobs[ i ] + ': ilo' );
		assert.equal( ihi[ 0 ], 0, jobs[ i ] + ': ihi' );
		assert.deepEqual( toArray( SCALE ), [ 0.0, 1.0 ], jobs[ i ] + ': scale (0-based permutation indices)' );
		assert.deepEqual( toArray( reinterpret( A, 0 ) ), [ 1.0, 1.0, 0.0, 0.0, 2.0, -1.0, 3.0, 0.5 ], jobs[ i ] + ': A unchanged' );
	}
	// N = 1 is the same return:
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	assert.equal( zgebal( 'both', 1, new Complex128Array( [ 5.0, 3.0 ] ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0 ), 0, 'N=1: info' );
	assert.equal( ilo[ 0 ], 0, 'N=1: ilo' );
	assert.equal( ihi[ 0 ], 0, 'N=1: ihi' );
});

test( 'zgebal: a NaN in a row or column norm returns -3 with ilo, ihi bounding the block being scaled', function t() {
	// Column-major 4x4; row 3 and column 0 are isolated (reference ILO = 2, IHI = 3, 1-based); A(1,2) is NaN:
	const vals = [
		1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		2.0, 0.0, 5.0, 1.0, 7.0, -1.0, 0.0, 0.0,
		3.0, 2.0, NaN, 0.0, 8.0, 0.5, 0.0, 0.0,
		4.0, 0.0, 6.0, 1.0, 9.0, 0.0, 10.0, 2.0
	];
	let SCALE;
	let info;
	let ilo;
	let ihi;

	SCALE = new Float64Array( 4 );
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	info = zgebal( 'both', 4, new Complex128Array( vals ), 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, -3, 'both: info' );
	assert.equal( ilo[ 0 ], 1, 'both: ilo' );
	assert.equal( ihi[ 0 ], 2, 'both: ihi' );
	assert.equal( SCALE[ 0 ], 0.0, 'both: scale[0] (row/column 0 isolated in place)' );
	assert.equal( SCALE[ 3 ], 3.0, 'both: scale[3] (row/column 3 isolated in place)' );

	// JOB=scale: no permutation, so the block is the whole matrix:
	SCALE = new Float64Array( 4 );
	ilo = new Int32Array( [ -99 ] );
	ihi = new Int32Array( [ -99 ] );
	info = zgebal( 'scale', 4, new Complex128Array( vals ), 1, 4, 0, ilo, ihi, SCALE, 1, 0 );
	assert.equal( info, -3, 'scale: info' );
	assert.equal( ilo[ 0 ], 0, 'scale: ilo' );
	assert.equal( ihi[ 0 ], 3, 'scale: ihi' );
});
