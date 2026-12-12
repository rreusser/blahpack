/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhpgvx from './../lib/strided.js';

// FIXTURES //

import itype1_v_a_u from './fixtures/itype1_v_a_u.json' with { type: 'json' };
import itype1_v_a_l from './fixtures/itype1_v_a_l.json' with { type: 'json' };
import itype1_n_a_l from './fixtures/itype1_n_a_l.json' with { type: 'json' };
import itype1_v_v_u from './fixtures/itype1_v_v_u.json' with { type: 'json' };
import itype1_v_i_l from './fixtures/itype1_v_i_l.json' with { type: 'json' };
import itype2_v_a_u from './fixtures/itype2_v_a_u.json' with { type: 'json' };
import itype3_v_a_l from './fixtures/itype3_v_a_l.json' with { type: 'json' };
import itype3_v_i_u from './fixtures/itype3_v_i_u.json' with { type: 'json' };
import itype1_n_v_u from './fixtures/itype1_n_v_u.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import itype2_v_i_l from './fixtures/itype2_v_i_l.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {

	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = Math.abs( actual - expected ) / denom;
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;

	assert.equal( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a typed array slice to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @param {NonNegativeInteger} start - start index
* @param {NonNegativeInteger} end - end index
* @returns {Array} output array
*/
function toArray( arr, start, end ) {
	const out = [];
	let i;

	for ( i = start; i < end; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Extracts complex magnitudes from interleaved re/im float64 array.
*
* @private
* @param {Array} arr - interleaved re/im values
* @returns {Array} array of magnitudes
*/
function complexMagnitudes( arr ) {
	const out = [];
	let i;

	for ( i = 0; i < arr.length; i += 2 ) {
		out.push( Math.sqrt( ( arr[ i ] * arr[ i ] ) + ( arr[ i + 1 ] * arr[ i + 1 ] ) ) ); // eslint-disable-line max-len
	}
	return out;
}

/**
* Runs zhpgvx with standard workspace allocation.
*
* @private
* @param {integer} itype - problem type
* @param {string} jobz - job type
* @param {string} range - range type
* @param {string} uplo - triangle type
* @param {NonNegativeInteger} N - matrix order
* @param {Complex128Array} AP - packed matrix A
* @param {Complex128Array} BP - packed matrix B
* @param {number} vl - lower value bound
* @param {number} vu - upper value bound
* @param {integer} il - lower index bound
* @param {integer} iu - upper index bound
* @param {number} abstol - convergence tolerance
* @returns {Object} result with info, M, w, Z, Zv, IFAIL
*/
function runZhpgvx( itype, jobz, range, uplo, N, AP, BP, vl, vu, il, iu, abstol ) { // eslint-disable-line max-len, max-params
	const m = new Int32Array( 1 );

	const WORK = new Complex128Array( Math.max( 256, (2 * N) + 100 ) );
	const RWORK = new Float64Array( Math.max( 256, (7 * N) + 100 ) );
	const IWORK = new Int32Array( (5 * N) + 10 );
	const IFAIL = new Int32Array( N + 1 );
	const w = new Float64Array( N );
	const Z = new Complex128Array( N * N );
	const Zv = reinterpret( Z, 0 );

	const info = zhpgvx( itype, jobz, range, uplo, N, AP, 1, 0, BP, 1, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z,
		'Zv': Zv,
		'IFAIL': IFAIL
	};
}

// Hermitian 3x3:
// A = [4     1-i    2   ]
//     [1+i   5     3-i  ]
//     [2     3+i    6   ]

// B = [4     1-i    0   ]
//     [1+i   5      i   ]
//     [0     -i     3   ]

/**
* Returns A in upper packed format (3x3, interleaved re/im).
*
* @private
* @returns {Complex128Array} packed upper A
*/
function makeAPUpper3( ) {
	return new Complex128Array( [ 4, 0, 1, -1, 5, 0, 2, 0, 3, -1, 6, 0 ] );
}

/**
* Returns A in lower packed format (3x3, interleaved re/im).
*
* @private
* @returns {Complex128Array} packed lower A
*/
function makeAPLower3( ) {
	return new Complex128Array( [ 4, 0, 1, 1, 2, 0, 5, 0, 3, 1, 6, 0 ] );
}

/**
* Returns B in upper packed format (3x3, interleaved re/im).
*
* @private
* @returns {Complex128Array} packed upper B
*/
function makeBPUpper3( ) {
	return new Complex128Array( [ 4, 0, 1, -1, 5, 0, 0, 0, 0, 1, 3, 0 ] );
}

/**
* Returns B in lower packed format (3x3, interleaved re/im).
*
* @private
* @returns {Complex128Array} packed lower B
*/
function makeBPLower3( ) {
	return new Complex128Array( [ 4, 0, 1, 1, 0, 0, 5, 0, 0, -1, 3, 0 ] );
}

/**
* Asserts that IFAIL matches a reference fixture's `ifail` in the JS convention: 0-based indices, -1 where the reference stores 0 ('none').
*
* @private
* @param {Int32Array} IFAIL - computed IFAIL
* @param {Object} tc - fixture (no-op when it has no `ifail`)
*/
function assertIfail( IFAIL, tc ) {
	let i;
	if ( !tc.ifail ) {
		return;
	}
	for ( i = 0; i < tc.ifail.length; i++ ) {
		assert.equal( IFAIL[ i ], ( tc.ifail[ i ] === 0 ) ? -1 : tc.ifail[ i ] - 1, 'IFAIL[' + i + '] (reference ' + tc.ifail[ i ] + ')' );
	}
}

// TESTS //

test( 'zhpgvx: itype1, V, A, U (all eigenvalues + vectors, upper)', function t() { // eslint-disable-line max-len

	const tc = itype1_v_a_u;
	const r = runZhpgvx( 1, 'compute-vectors', 'all', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
});

test( 'zhpgvx: itype1, V, A, L (all eigenvalues + vectors, lower)', function t() { // eslint-disable-line max-len

	const tc = itype1_v_a_l;
	const r = runZhpgvx( 1, 'compute-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
});

test( 'zhpgvx: itype1, N, A, L (eigenvalues only)', function t() {

	const tc = itype1_n_a_l;
	const r = runZhpgvx( 1, 'no-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'zhpgvx: itype1, V, V, U (value range)', function t() {

	const tc = itype1_v_v_u;
	const r = runZhpgvx( 1, 'compute-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: itype1, V, I, L (index range)', function t() {

	const tc = itype1_v_i_l;
	const r = runZhpgvx( 1, 'compute-vectors', 'index', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 1, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: itype2, V, A, U', function t() {

	const tc = itype2_v_a_u;
	const r = runZhpgvx( 2, 'compute-vectors', 'all', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: itype3, V, A, L', function t() {

	const tc = itype3_v_a_l;
	const r = runZhpgvx( 3, 'compute-vectors', 'all', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: itype3, V, I, U (index range)', function t() {

	const tc = itype3_v_i_u;
	const r = runZhpgvx( 3, 'compute-vectors', 'index', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0, 0, 1, 2, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: itype1, N, V, U (eigenvalues only, value range)', function t() {

	const tc = itype1_n_v_u;
	const r = runZhpgvx( 1, 'no-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'zhpgvx: N=0 quick return', function t() {
	const m = new Int32Array( 1 );

	const AP = new Complex128Array( 1 );
	const BP = new Complex128Array( 1 );
	const w = new Float64Array( 1 );
	const Z = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const IFAIL = new Int32Array( 1 );
	const info = zhpgvx( 1, 'compute-vectors', 'all', 'upper', 0, AP, 1, 0, BP, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 0 );
});

test( 'zhpgvx: N=1', function t() {

	const tc = n_one;
	const r = runZhpgvx( 1, 'compute-vectors', 'all', 'upper', 1, new Complex128Array( [ 6.0, 0.0 ] ), new Complex128Array( [ 2.0, 0.0 ] ), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 ) ), complexMagnitudes( tc.Z ), 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: non-positive definite B', function t() {

	const tc = not_posdef;
	const r = runZhpgvx( 1, 'compute-vectors', 'all', 'lower', 2, new Complex128Array( [ 1, 0, 0, 0, 1, 0 ] ), new Complex128Array( [ -1, 0, 0, 0, 1, 0 ] ), 0, 0, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
});

test( 'zhpgvx: itype2, V, I, L (index range)', function t() {

	const tc = itype2_v_i_l;
	const r = runZhpgvx( 2, 'compute-vectors', 'index', 'lower', 3, makeAPLower3(), makeBPLower3(), 0, 0, 1, 2, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'zhpgvx: IFAIL is 0-based with -1 for none (reference fixture itype1_v_v_u: IFAIL = 0)', function t() {

	const tc = itype1_v_v_u;
	const r = runZhpgvx( 1, 'compute-vectors', 'value', 'upper', 3, makeAPUpper3(), makeBPUpper3(), 0.5, 1.5, 0, 0, 0 ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	assertArrayClose( complexMagnitudes( toArray( r.Zv, 0, 2 * 3 * r.M ) ), complexMagnitudes( tc.Z ), 1e-12, 'Z' ); // eslint-disable-line max-len
	assert.deepEqual( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ), tc.ifail.map( function toJs( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	}), 'IFAIL' );
	assert.ok( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ).every( function isNone( v ) {
		return v === -1;
	}), 'every eigenvector converged: IFAIL is -1 (reference 0)' );
});

test( 'zhpgvx: range index forwards 0-based il/iu: (0, N-1) equals range all bit for bit; (0, N-2) and (1, N-1) select the matching subsets', function t() {
	const N = 3;
	const all = runZhpgvx( 1, 'compute-vectors', 'all', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 0, 0, 0 );
	const full = runZhpgvx( 1, 'compute-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 0, N - 1, 0 );
	const lo = runZhpgvx( 1, 'compute-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 0, N - 2, 0 );
	const hi = runZhpgvx( 1, 'compute-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 1, N - 1, 0 );
	let i;
	assert.equal( all.info, 0, 'all info' );
	assert.equal( full.info, 0, 'full info' );
	assert.equal( full.M, N, 'full M' );
	assert.deepStrictEqual( full.w, all.w, 'full-index w equals range all' );
	assert.deepStrictEqual( full.Zv, all.Zv, 'full-index Z equals range all' );
	assert.equal( lo.info, 0, 'lo info' );
	assert.equal( hi.info, 0, 'hi info' );
	assert.equal( lo.M, N - 1, 'lo M' );
	assert.equal( hi.M, N - 1, 'hi M' );
	for ( i = 0; i < N - 1; i++ ) {
		assertClose( lo.w[ i ], all.w[ i ], 1e-13, 'lo w[' + i + ']' );
		assertClose( hi.w[ i ], all.w[ i + 1 ], 1e-13, 'hi w[' + i + ']' );
	}
});

test( 'zhpgvx: range index bounds are 0-based (0 <= il <= iu <= N-1; il = 0, iu = -1 for N = 0)', function t() {
	const N = 3;
	let r;
	assert.throws( function throws() {
		runZhpgvx( 1, 'no-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, -1, 1, 0 );
	}, RangeError, 'il = -1' );
	assert.throws( function throws() {
		runZhpgvx( 1, 'no-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, N, N, 0 );
	}, RangeError, 'il = N' );
	assert.throws( function throws() {
		runZhpgvx( 1, 'no-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 0, N, 0 );
	}, RangeError, 'iu = N' );
	assert.throws( function throws() {
		runZhpgvx( 1, 'no-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, 2, 1, 0 );
	}, RangeError, 'iu < il' );
	r = runZhpgvx( 1, 'no-vectors', 'index', 'lower', N, makeAPLower3(), makeBPLower3(), 0, 0, N - 1, N - 1, 0 );
	assert.equal( r.info, 0, 'il = iu = N-1 info' );
	assert.equal( r.M, 1, 'il = iu = N-1 M' );
	r = runZhpgvx( 1, 'no-vectors', 'index', 'lower', 0, new Complex128Array( 1 ), new Complex128Array( 1 ), 0, 0, 0, -1, 0 );
	assert.equal( r.info, 0, 'N = 0 info' );
	assert.equal( r.M, 0, 'N = 0 M' );
});
